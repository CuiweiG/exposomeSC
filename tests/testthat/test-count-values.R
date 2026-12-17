# tests/testthat/test-count-values.R
# The functions that sum the "counts" assay expect raw counts and warn once
# per call when the assay holds values that are not whole numbers.

## Twelve donors with twelve cells of each of two cell types, 30 genes and
## a CITE-seq layer of two proteins. G1 to G4 and the metabolite M1 follow
## E1, so that the networks have something to select. With `fraction`, that
## share of the count entries, spread over the matrix, gets 0.5 added; with
## `sparse` the counts are a dgCMatrix of which most entries are an unstored
## zero, so that the share over the stored values alone is not the share
## over all entries. With `protein_fraction`, that share of the altExp
## protein counts gets 0.5 added.
.make_count_scee <- function(fraction = 0, sparse = FALSE,
                             protein_fraction = 0) {
    withr::local_seed(20261217)
    donors <- sprintf("D%02d", 1:12)
    donor <- rep(donors, each = 24L)
    celltype <- rep(rep(c("Mono", "NK"), each = 12L), 12L)
    cells <- paste0("c", seq_along(donor))
    e1 <- stats::setNames(round(stats::rnorm(12L), 3), donors)
    counts <- matrix(stats::rpois(30L * length(donor), 6), nrow = 30L,
        dimnames = list(paste0("G", 1:30), cells))
    for (gene in 1:4) {
        counts[gene, ] <- stats::rpois(length(donor), 6 * exp(e1[donor]))
    }
    storage.mode(counts) <- "double"
    ## a count below 7 becomes an unstored zero of the sparse matrix
    if (sparse) counts[counts < 7] <- 0
    add_fraction <- function(values, fraction) {
        n_fraction <- round(fraction * length(values))
        where <- round(seq(1, length(values), length.out = n_fraction))
        values[where] <- values[where] + 0.5
        values
    }
    if (fraction > 0) counts <- add_fraction(counts, fraction)
    if (sparse) counts <- methods::as(counts, "CsparseMatrix")
    proteins <- matrix(stats::rpois(2L * length(donor), 5), nrow = 2L,
        dimnames = list(c("P1", "P2"), cells))
    if (protein_fraction > 0)
        proteins <- add_fraction(proteins, protein_fraction)
    sce <- SingleCellExperiment::SingleCellExperiment(
        assays = list(counts = counts),
        colData = S4Vectors::DataFrame(donor_id = donor, cell_type = celltype,
            row.names = cells))
    SingleCellExperiment::altExp(sce, "CITE") <-
        SummarizedExperiment::SummarizedExperiment(
            assays = list(counts = proteins))
    exp_mat <- cbind(E1 = e1, E2 = round(stats::rnorm(12L), 3),
        age = round(stats::runif(12L, 25, 70)))
    rownames(exp_mat) <- donors
    build_scee(sce, exp_mat, sample_col = "donor_id")
}

.count_metabolites <- function(scee) {
    withr::local_seed(20261218)
    e1 <- exposureData(scee)[, "E1"]
    metab <- matrix(stats::rnorm(36L), nrow = 12L,
        dimnames = list(rownames(exposureData(scee)), paste0("M", 1:3)))
    metab[, "M1"] <- metab[, "M1"] + 2 * e1
    metab
}

.count_warning <- paste("The 'counts' assay holds values that are not",
    "whole numbers (2.5% of its entries); raw counts are expected.")

## The warnings of a call about the values of the counts assay; the call's
## other warnings and its messages are dropped.
.count_warnings <- function(code) {
    warnings <- character()
    withCallingHandlers(suppressMessages(code), warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
    })
    grep("'counts' assay", warnings, fixed = TRUE, value = TRUE)
}

## Each function that sums the counts assay, called on `scee`.
.count_calls <- function(scee) {
    calls <- list(
        run_sc_exwas = function() run_sc_exwas(scee, exposure = "E1",
            min_cells = 5L),
        run_multi_exwas = function() run_multi_exwas(scee,
            exposures = c("E1", "E2"), min_cells = 5L),
        donor_pseudobulk = function() donor_pseudobulk(scee, min_cells = 5L),
        run_dose_response = function() run_dose_response(scee,
            exposure = "E1", celltype = "Mono", min_cells = 5L,
            max_degree = 2L, target_genes = "G1"),
        run_interaction_test = function() run_interaction_test(scee,
            exposure = "E1", min_cells = 5L, target_genes = "G1"),
        run_sc_mixture = function() run_sc_mixture(scee,
            exposures = c("E1", "E2"), celltype = "Mono", min_cells = 5L,
            target_genes = "G1"),
        run_sc_exwas_pb_offset = function() run_sc_exwas_pb_offset(scee,
            exposure = "E1", target_genes = "G1")
    )
    if (requireNamespace("DESeq2", quietly = TRUE)) {
        ## DESeq2 itself refuses counts that are not whole numbers; the
        ## failure is a warning with on_error = "skip"
        calls$run_sc_exwas_DESeq2 <- function() run_sc_exwas(scee,
            exposure = "E1", min_cells = 5L, method = "DESeq2",
            on_error = "skip")
    }
    if (requireNamespace("variancePartition", quietly = TRUE)) {
        calls$run_sc_exwas_voom_dream <- function() run_sc_exwas(scee,
            exposure = "E1", min_cells = 5L, method = "voom_dream")
    }
    if (requireNamespace("mgcv", quietly = TRUE)) {
        calls$run_dose_response_gam <- function() run_dose_response_gam(scee,
            exposure = "E1", celltype = "Mono", min_cells = 5L,
            target_genes = "G1", loocv = FALSE)
    }
    if (requireNamespace("qgcomp", quietly = TRUE)) {
        calls$run_mixture_qgcomp <- function() run_mixture_qgcomp(scee,
            exposures = c("E1", "E2"), celltype = "Mono", min_cells = 5L,
            target_genes = "G1")
    }
    if (requireNamespace("lme4", quietly = TRUE) &&
            requireNamespace("lmerTest", quietly = TRUE)) {
        calls$run_sc_exwas_glmm <- function() run_sc_exwas_glmm(scee,
            exposure = "E1", target_genes = "G1")
    }
    if (requireNamespace("glasso", quietly = TRUE)) {
        metab <- .count_metabolites(scee)
        calls$run_celltype_network <- function() run_celltype_network(scee,
            metab, celltype = "Mono", method = "block_glasso",
            stability = FALSE, top_var_genes = 10L, transform = "log_cpm",
            min_cells = 5L)
        calls$run_exposure_network <- function() run_exposure_network(scee,
            metab, celltype = "Mono", exposure = "E1",
            selection_method = "univariate", fdr_threshold = 0.2,
            network_method = "block_glasso", transform = "log_cpm",
            min_cells = 5L)
    }
    if (requireNamespace("metafor", quietly = TRUE) &&
            requireNamespace("ppcor", quietly = TRUE)) {
        calls$run_cell_coupling <- function() run_cell_coupling(scee,
            genes = "G1", proteins = "P1", exposure = "E1",
            celltype = "Mono", altexp_name = "CITE", min_cells = 10L,
            min_donors = 10L)
    }
    calls
}

test_that("each function that sums the counts warns once about fractions", {
    fractional <- .make_count_scee(fraction = 0.025)
    calls <- .count_calls(fractional)
    for (name in names(calls)) {
        expect_identical(.count_warnings(calls[[name]]()), .count_warning,
            info = name)
    }
})

test_that("whole-number counts give no warning about their values", {
    calls <- .count_calls(.make_count_scee())
    for (name in names(calls)) {
        expect_identical(.count_warnings(calls[[name]]()), character(),
            info = name)
    }
})

test_that("the share of fractions is that of all entries of a sparse assay", {
    sparse <- .make_count_scee(fraction = 0.025, sparse = TRUE)
    stored <- SummarizedExperiment::assay(sparse, "counts")
    expect_s4_class(stored, "dgCMatrix")
    ## most entries are an unstored zero, so a share over the stored values
    ## alone would be several times the share over all entries
    expect_lt(length(stored@x), 0.5 * length(stored))
    expect_identical(
        .count_warnings(donor_pseudobulk(sparse, min_cells = 5L)),
        .count_warning)
    whole <- .make_count_scee(sparse = TRUE)
    expect_identical(
        .count_warnings(donor_pseudobulk(whole, min_cells = 5L)),
        character())
    ## a missing value is not a whole number either
    counts <- SummarizedExperiment::assay(whole, "counts")
    counts[1L, 1L] <- NA
    SummarizedExperiment::assay(whole, "counts") <- counts
    share <- 100 / length(counts)
    expect_identical(
        .count_warnings(donor_pseudobulk(whole, min_cells = 5L)),
        paste0("The 'counts' assay holds values that are not whole numbers (",
            format(signif(share, 2), scientific = FALSE), "% of its ",
            "entries); raw counts are expected."))
})

test_that("a missing value of an integer assay is not a whole number", {
    scee <- .make_count_scee()
    counts <- SummarizedExperiment::assay(scee, "counts")
    storage.mode(counts) <- "integer"
    SummarizedExperiment::assay(scee, "counts") <- counts
    expect_type(SummarizedExperiment::assay(scee, "counts"), "integer")
    expect_identical(
        .count_warnings(donor_pseudobulk(scee, min_cells = 5L)), character())
    counts[1L, 1L] <- NA_integer_
    SummarizedExperiment::assay(scee, "counts") <- counts
    share <- 100 / length(counts)
    expect_identical(
        .count_warnings(donor_pseudobulk(scee, min_cells = 5L)),
        paste0("The 'counts' assay holds values that are not whole numbers (",
            format(signif(share, 2), scientific = FALSE), "% of its ",
            "entries); raw counts are expected."))
})

test_that("run_cell_coupling checks the protein counts of its altExp", {
    skip_if_not_installed("metafor")
    skip_if_not_installed("ppcor")
    scee <- .make_count_scee(protein_fraction = 0.05)
    proteins <- SummarizedExperiment::assay(
        SingleCellExperiment::altExp(scee, "CITE"), "counts")
    expect_gt(mean(proteins != round(proteins)), 0)
    coupling <- function() run_cell_coupling(scee, genes = "G1",
        proteins = "P1", exposure = "E1", celltype = "Mono",
        altexp_name = "CITE", min_cells = 10L, min_donors = 10L)
    expect_identical(.count_warnings(coupling()),
        paste("The 'counts' assay of the 'CITE' altExp holds values that are",
            "not whole numbers (5% of its entries); raw counts are",
            "expected."))
    ## whole protein counts give no warning
    expect_identical(.count_warnings(
        run_cell_coupling(.make_count_scee(), genes = "G1", proteins = "P1",
            exposure = "E1", celltype = "Mono", altexp_name = "CITE",
            min_cells = 10L, min_donors = 10L)), character())
})
