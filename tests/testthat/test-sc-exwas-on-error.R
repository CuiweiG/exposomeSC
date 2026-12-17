# tests/testthat/test-sc-exwas-on-error.R
# An error of the backend for one cell type: the default stops, and
# on_error = "skip" leaves the cell type out and records it.

## Two cell types in 16 donors. G40 has counts in NK cells only: the
## expression filters leave it out of Mono, so a stand-in for a backend
## recognises the NK fit by it. With small_type = TRUE a third cell type, B,
## has cells in four donors, fewer than min_donors.
.make_failure_scee <- function(small_type = FALSE) {
    withr::local_seed(20261216)
    donors <- sprintf("D%02d", 1:16)
    donor <- rep(donors, each = 40)
    celltype <- rep(rep(c("Mono", "NK"), each = 20), 16)
    if (small_type) {
        donor <- c(donor, rep(donors[1:4], each = 20))
        celltype <- c(celltype, rep("B", 80))
    }
    genes <- paste0("G", 1:40)
    counts <- matrix(
        stats::rnbinom(length(genes) * length(donor), mu = 8, size = 5),
        nrow = length(genes),
        dimnames = list(genes, paste0("cell", seq_along(donor))))
    counts["G40", celltype != "NK"] <- 0L
    sce <- SingleCellExperiment::SingleCellExperiment(
        assays = list(counts = counts),
        colData = S4Vectors::DataFrame(donor_id = donor,
            cell_type = celltype))
    exp_mat <- cbind(E1 = stats::rnorm(16), E2 = stats::rnorm(16))
    rownames(exp_mat) <- donors
    build_scee(sce, exp_mat, sample_col = "donor_id")
}

## Stand-ins for the fitting function of a backend, until the calling
## function returns: they stop for the fit that contains G40 and otherwise
## call the function they replace.
.local_failing_backend <- function(method, env = parent.frame()) {
    stop_for_nk <- function(real) {
        ## the function replaced, looked up before the stand-in is in place
        force(real)
        function(object, ...) {
            if ("G40" %in% rownames(object)) stop("simulated backend error")
            real(object, ...)
        }
    }
    switch(method,
        edgeR = testthat::local_mocked_bindings(
            glmQLFit = stop_for_nk(edgeR::glmQLFit),
            .package = "edgeR", .env = env),
        DESeq2 = testthat::local_mocked_bindings(
            DESeq = stop_for_nk(DESeq2::DESeq),
            .package = "DESeq2", .env = env),
        voom_dream = testthat::local_mocked_bindings(
            voomWithDreamWeights = stop_for_nk(
                variancePartition::voomWithDreamWeights),
            .package = "variancePartition", .env = env))
}

## A stand-in that stops for every fit, so that more than one cell type
## fails in the same call.
.local_backend_always_failing <- function(env = parent.frame()) {
    testthat::local_mocked_bindings(
        glmQLFit = function(object, ...) stop("simulated backend error"),
        .package = "edgeR", .env = env)
}

.collect_warnings <- function(code) {
    warnings <- character()
    value <- withCallingHandlers(code, warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
    })
    list(value = value, warnings = warnings)
}

.failed_for_nk <- function(backend) {
    paste0(backend, " failed for cell type 'NK': simulated backend error\n")
}

.stops_because <- paste0("The call stops because leaving the cell type out ",
    "would shrink the family that padj_global adjusts over; ",
    "on_error = \"skip\" leaves it out with a warning.")

.left_out <- paste0("The cell type is left out (on_error = \"skip\"): ",
    "padj_global covers the fitted cell types only.")

## What every backend does when its fit of NK stops with an error. `backend`
## is the name of the backend in the messages.
.expect_on_error_contract <- function(method, backend) {
    scee <- .make_failure_scee()
    run <- function(...) {
        suppressMessages(run_sc_exwas(scee, exposure = "E1", method = method,
            ...))
    }
    reference <- run()
    expect_setequal(unique(reference$celltype), c("Mono", "NK"))
    mono <- as.data.frame(reference[reference$celltype == "Mono", ])

    .local_failing_backend(method)
    ## the default stops, names the cell type and gives the backend's message
    expect_error(run(), paste0(.failed_for_nk(backend), .stops_because),
        fixed = TRUE)
    expect_error(run(on_error = "stop"), .failed_for_nk(backend),
        fixed = TRUE)

    ## on_error = "skip" goes on without NK and says what that means
    skipped <- .collect_warnings(run(on_error = "skip"))
    failure_warnings <- grep("failed for cell type", skipped$warnings,
        fixed = TRUE, value = TRUE)
    expect_identical(failure_warnings,
        paste0(.failed_for_nk(backend), .left_out))
    result <- skipped$value
    expect_s4_class(result, "DataFrame")
    expect_identical(colnames(result), exposomeSC:::.sc_exwas_columns)
    expect_identical(unique(result$celltype), "Mono")
    expect_identical(S4Vectors::metadata(result)$failed_celltypes,
        c(NK = "simulated backend error"))
    expect_identical(names(S4Vectors::metadata(result)$diagnostics), "Mono")

    ## the Mono tests are those of the run in which nothing failed
    mono <- mono[match(result$gene, mono$gene), ]
    expect_identical(result$gene, mono$gene)
    expect_identical(result$pvalue, mono$pvalue)
    expect_identical(result$padj, mono$padj)
    ## padj_global is BH over the remaining tests: a smaller family than
    ## that of the two cell types, with other adjusted values
    expect_equal(result$padj_global,
        stats::p.adjust(mono$pvalue, method = "BH"), tolerance = 1e-12)
    expect_lt(nrow(result), nrow(reference))
    expect_false(isTRUE(all.equal(result$padj_global, mono$padj_global)))
}

test_that("an edgeR error for a cell type stops, or is skipped", {
    .expect_on_error_contract("edgeR", "edgeR")
})

test_that("a DESeq2 error for a cell type stops, or is skipped", {
    skip_if_not_installed("DESeq2")
    .expect_on_error_contract("DESeq2", "DESeq2")
})

test_that("a voom-dream error for a cell type stops, or is skipped", {
    skip_if_not_installed("variancePartition")
    skip_if_not_installed("limma")
    .expect_on_error_contract("voom_dream", "voom-dream")
})

test_that("on_error changes nothing when no cell type fails", {
    scee <- .make_failure_scee()
    default <- run_sc_exwas(scee, exposure = "E1")
    expect_identical(run_sc_exwas(scee, exposure = "E1", on_error = "skip"),
        default)
    expect_identical(run_sc_exwas(scee, exposure = "E1", on_error = "stop"),
        default)
    expect_identical(names(S4Vectors::metadata(default)),
        c("diagnostics", "parameters"))
    expect_null(S4Vectors::metadata(default)$failed_celltypes)
    expect_error(run_sc_exwas(scee, exposure = "E1", on_error = "ignore"),
        "should be one of")
})

test_that("a result is returned when the backend fails for every cell type", {
    scee <- .make_failure_scee()
    .local_failing_backend("edgeR")
    skipped <- .collect_warnings(run_sc_exwas(scee, exposure = "E1",
        celltypes = "NK", on_error = "skip"))
    expect_identical(skipped$warnings,
        paste0(.failed_for_nk("edgeR"), .left_out))
    expect_identical(nrow(skipped$value), 0L)
    expect_identical(colnames(skipped$value), exposomeSC:::.sc_exwas_columns)
    expect_identical(S4Vectors::metadata(skipped$value)$failed_celltypes,
        c(NK = "simulated backend error"))
    expect_length(S4Vectors::metadata(skipped$value)$diagnostics, 0L)
})

test_that("a cell type skipped for too few donors is not a backend failure", {
    scee <- .make_failure_scee(small_type = TRUE)
    too_few <- "Skipping B: only 4 complete donors with >= 10 cells."
    ## the default goes on without B, as it did, and records no failure
    fitted <- .collect_warnings(run_sc_exwas(scee, exposure = "E1"))
    expect_identical(fitted$warnings, too_few)
    expect_setequal(unique(fitted$value$celltype), c("Mono", "NK"))
    expect_null(S4Vectors::metadata(fitted$value)$failed_celltypes)
    expect_equal(fitted$value$padj_global,
        stats::p.adjust(fitted$value$pvalue, method = "BH"),
        tolerance = 1e-12)
    ## next to a failure, only the failed cell type is recorded
    .local_failing_backend("edgeR")
    skipped <- .collect_warnings(run_sc_exwas(scee, exposure = "E1",
        on_error = "skip"))
    expect_identical(skipped$warnings,
        c(too_few, paste0(.failed_for_nk("edgeR"), .left_out)))
    expect_identical(unique(skipped$value$celltype), "Mono")
    expect_identical(S4Vectors::metadata(skipped$value)$failed_celltypes,
        c(NK = "simulated backend error"))
})

test_that("every failed cell type is recorded when several fail", {
    scee <- .make_failure_scee()
    .local_backend_always_failing()
    skipped <- .collect_warnings(run_sc_exwas(scee, exposure = "E1",
        on_error = "skip"))
    ## the call goes on after the first failure, so both cell types are
    ## reported, in the order they were fitted
    expect_identical(skipped$warnings, paste0("edgeR failed for cell type '",
        c("Mono", "NK"), "': simulated backend error\n", .left_out))
    expect_identical(
        S4Vectors::metadata(skipped$value)$failed_celltypes,
        c(Mono = "simulated backend error", NK = "simulated backend error"))
    expect_identical(nrow(skipped$value), 0L)
    expect_length(S4Vectors::metadata(skipped$value)$diagnostics, 0L)
    ## the default stops at the first one
    expect_error(run_sc_exwas(scee, exposure = "E1"),
        "edgeR failed for cell type 'Mono': simulated backend error",
        fixed = TRUE)
})

test_that("a cell type given as a number is recorded under its own name", {
    scee <- .make_failure_scee()
    types <- SummarizedExperiment::colData(scee)$cell_type
    SummarizedExperiment::colData(scee)$cell_type <- match(types,
        c("Mono", "NK"))
    .local_backend_always_failing()
    skipped <- .collect_warnings(run_sc_exwas(scee, exposure = "E1",
        celltypes = c(1, 2), on_error = "skip"))
    expect_identical(S4Vectors::metadata(skipped$value)$failed_celltypes,
        c(`1` = "simulated backend error", `2` = "simulated backend error"))
})

test_that("a condition message that is not one string is recorded whole", {
    scee <- .make_failure_scee()
    testthat::local_mocked_bindings(
        glmQLFit = function(object, ...) {
            stop(structure(class = c("odd_error", "error", "condition"),
                list(message = c("first line", "second line"), call = NULL)))
        },
        .package = "edgeR")
    skipped <- .collect_warnings(run_sc_exwas(scee, exposure = "E1",
        celltypes = "Mono", on_error = "skip"))
    expect_identical(S4Vectors::metadata(skipped$value)$failed_celltypes,
        c(Mono = "first line\nsecond line"))
    expect_identical(skipped$warnings, paste0(
        "edgeR failed for cell type 'Mono': first line\nsecond line\n",
        .left_out))
})

test_that("run_multi_exwas stops for a failed cell type unless it is skipped", {
    scee <- .make_failure_scee()
    run <- function(...) {
        suppressMessages(run_multi_exwas(scee, exposures = c("E1", "E2"),
            ...))
    }
    reference <- as.data.frame(run())
    mono <- reference[reference$celltype == "Mono", ]

    .local_failing_backend("edgeR")
    expect_error(run(),
        paste0("run_sc_exwas() failed for exposure 'E1': ",
            .failed_for_nk("edgeR"), .stops_because),
        fixed = TRUE)

    ## on_error is passed on: one warning for each exposure
    skipped <- .collect_warnings(run(on_error = "skip"))
    expect_identical(skipped$warnings,
        rep(paste0(.failed_for_nk("edgeR"), .left_out), 2L))
    result <- skipped$value
    expect_identical(unique(result$celltype), "Mono")
    expect_setequal(unique(result$exposure), c("E1", "E2"))
    ## padj_all is BH over the tests that are left
    key <- function(table) paste(table$exposure, table$gene)
    mono <- mono[match(key(result), key(mono)), ]
    expect_identical(result$pvalue, mono$pvalue)
    expect_equal(result$padj_all,
        stats::p.adjust(mono$pvalue, method = "BH"), tolerance = 1e-12)
    expect_false(isTRUE(all.equal(result$padj_all, mono$padj_all)))
    per_exposure <- S4Vectors::metadata(result)$per_exposure
    expect_identical(names(per_exposure), c("E1", "E2"))
    for (exposure in c("E1", "E2")) {
        expect_identical(per_exposure[[exposure]]$failed_celltypes,
            c(NK = "simulated backend error"))
        expect_identical(names(per_exposure[[exposure]]$diagnostics), "Mono")
    }
})
