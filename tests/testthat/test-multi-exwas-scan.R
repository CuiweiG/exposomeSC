# tests/testthat/test-multi-exwas-scan.R
# run_multi_exwas() aggregates, filters and computes the library sizes of a
# cell type once for each set of donors, and its results are those of
# separate run_sc_exwas() calls.

## Twelve donors with twelve cells of each of two cell types. E1 and E2 are
## complete; E3 is missing in D02 and D05, so its donors are fewer.
.make_scan_scee <- function() {
    withr::local_seed(20261217)
    donors <- sprintf("D%02d", 1:12)
    donor <- rep(donors, each = 24L)
    celltype <- rep(rep(c("Mono", "NK"), each = 12L), 12L)
    genes <- paste0("G", 1:40)
    gene_mean <- exp(seq(log(0.5), log(30), length.out = length(genes)))
    counts <- matrix(
        stats::rnbinom(length(genes) * length(donor), mu = gene_mean,
            size = 4),
        nrow = length(genes),
        dimnames = list(genes, paste0("c", seq_along(donor))))
    sce <- SingleCellExperiment::SingleCellExperiment(
        assays = list(counts = counts),
        colData = S4Vectors::DataFrame(donor_id = donor,
            cell_type = celltype))
    e3 <- round(stats::rnorm(12L), 3)
    e3[c(2L, 5L)] <- NA
    exp_mat <- cbind(E1 = round(stats::rnorm(12L), 3),
        E2 = rep(c(0, 1), 6L), E3 = e3,
        age = round(stats::runif(12L, 25, 70)))
    rownames(exp_mat) <- donors
    build_scee(sce, exp_mat, sample_col = "donor_id")
}

.scan_exposures <- c("E1", "E2", "E3")

## The value of a call and its warnings, in order; messages are dropped.
.with_warnings <- function(code) {
    warnings <- character()
    value <- withCallingHandlers(suppressMessages(code),
        warning = function(w) {
            warnings <<- c(warnings, conditionMessage(w))
            invokeRestart("muffleWarning")
        })
    list(value = value, warnings = warnings)
}

## run_multi_exwas() and one run_sc_exwas() call for each exposure, with the
## same settings: the rows, the metadata and the warnings must agree.
.expect_scan_matches_single_calls <- function(scee, settings) {
    multi <- .with_warnings(do.call(run_multi_exwas, c(list(scee,
        exposures = .scan_exposures, covariates = "age"), settings)))
    single_warnings <- character()
    for (exposure in .scan_exposures) {
        single <- .with_warnings(do.call(run_sc_exwas, c(list(scee,
            exposure = exposure, covariates = "age"), settings)))
        single_warnings <- c(single_warnings, single$warnings)
        rows <- as.data.frame(multi$value)
        rows <- rows[rows$exposure == exposure, colnames(single$value),
            drop = FALSE]
        rownames(rows) <- NULL
        expected <- as.data.frame(single$value)
        rownames(expected) <- NULL
        expect_gt(nrow(expected), 0L)
        expect_identical(rows, expected)
        expect_identical(
            S4Vectors::metadata(multi$value)$per_exposure[[exposure]],
            S4Vectors::metadata(single$value))
    }
    expect_identical(multi$warnings, single_warnings)
}

test_that("a scan gives what separate run_sc_exwas() calls give", {
    scee <- .make_scan_scee()
    .expect_scan_matches_single_calls(scee, list())
    .expect_scan_matches_single_calls(scee,
        list(filter_method = "filterByExpr"))
    .expect_scan_matches_single_calls(scee, list(filter_genes = FALSE))
    skip_if_not_installed("DESeq2")
    .expect_scan_matches_single_calls(scee, list(method = "DESeq2"))
    skip_if_not_installed("variancePartition")
    .expect_scan_matches_single_calls(scee, list(method = "voom_dream"))
})

test_that("a scan warns for each exposure that loses a cell type", {
    scee <- .make_scan_scee()
    ## no gene passes this filter, in either cell type, for any exposure
    run <- .with_warnings(run_multi_exwas(scee, exposures = .scan_exposures,
        covariates = "age", filter_min_total_count = 1e9))
    expect_identical(nrow(run$value), 0L)
    expect_identical(run$warnings, rep(paste0("Skipping ", c("Mono", "NK"),
        ": no gene passed expression filtering."), 3L))
})

## Counts of the calls of the steps that a scan does once for each cell type
## or set of donors, until the calling test ends.
.local_step_counter <- function(env = parent.frame()) {
    counts <- new.env()
    counted <- function(name, real) {
        force(real)
        counts[[name]] <- 0L
        function(...) {
            counts[[name]] <- counts[[name]] + 1L
            real(...)
        }
    }
    testthat::local_mocked_bindings(
        .pseudobulk_aggregate = counted("aggregate", .pseudobulk_aggregate),
        .edger_keep = counted("edger_filter", .edger_keep),
        .detected_in_donors = counted("detected_filter", .detected_in_donors),
        .deseq2_size_factors = counted("deseq2_size_factors",
            .deseq2_size_factors),
        .voom_norm_factors = counted("voom_norm_factors", .voom_norm_factors),
        .package = "exposomeSC", .env = env)
    counts
}

test_that("a scan aggregates once per cell type and filters per donor set", {
    scee <- .make_scan_scee()
    scan <- function(...) {
        suppressWarnings(suppressMessages(run_multi_exwas(scee,
            exposures = .scan_exposures, covariates = "age", ...)))
    }
    ## two cell types: one aggregation each, and one filter for the donors of
    ## E1 and E2 and one for the fewer donors of E3
    counts <- .local_step_counter()
    scan()
    expect_identical(counts$aggregate, 2L)
    expect_identical(counts$edger_filter, 4L)
    ## filterByExpr uses the design, so it is run for every exposure
    counts <- .local_step_counter()
    scan(filter_method = "filterByExpr")
    expect_identical(counts$aggregate, 2L)
    expect_identical(counts$edger_filter, 6L)
    ## a call of run_sc_exwas() on its own aggregates every time
    counts <- .local_step_counter()
    for (exposure in c("E1", "E2")) {
        suppressWarnings(run_sc_exwas(scee, exposure = exposure))
    }
    expect_identical(counts$aggregate, 4L)
    skip_if_not_installed("DESeq2")
    counts <- .local_step_counter()
    scan(method = "DESeq2")
    expect_identical(counts$aggregate, 2L)
    expect_identical(counts$detected_filter, 4L)
    expect_identical(counts$deseq2_size_factors, 4L)
    skip_if_not_installed("variancePartition")
    counts <- .local_step_counter()
    scan(method = "voom_dream")
    expect_identical(counts$aggregate, 2L)
    expect_identical(counts$detected_filter, 4L)
    expect_identical(counts$voom_norm_factors, 4L)
})

test_that("a scan ends with the call, also when the call fails", {
    scee <- .make_scan_scee()
    suppressWarnings(suppressMessages(run_multi_exwas(scee,
        exposures = c("E1", "E2"))))
    expect_null(.sc_exwas_scan_state$scan)
    testthat::local_mocked_bindings(
        glmQLFit = function(...) stop("simulated backend error"),
        .package = "edgeR")
    expect_error(suppressMessages(run_multi_exwas(scee,
        exposures = c("E1", "E2"))), "simulated backend error")
    expect_null(.sc_exwas_scan_state$scan)
})
