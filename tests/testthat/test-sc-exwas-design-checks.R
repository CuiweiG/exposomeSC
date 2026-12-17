# tests/testthat/test-sc-exwas-design-checks.R
# The design checks that run before the model of a cell type is fitted are
# the same for every backend: the support of each group of a binary
# exposure, the identifiability of the exposure and the dropping of
# collinear covariates.

## Twelve donors and two cell types. E_bin is 0 in D01 to D06 and 1 in D07
## to D12; D07 to D09 have four NK cells each, fewer than min_cells, so NK
## has six unexposed and three exposed donors. E_flat takes one value in
## every donor, and age2 is twice age.
.make_design_check_scee <- function() {
    withr::local_seed(20261217)
    donors <- sprintf("D%02d", 1:12)
    nk_cells <- ifelse(donors %in% c("D07", "D08", "D09"), 4L, 12L)
    donor <- c(rep(donors, each = 12L), rep(donors, times = nk_cells))
    celltype <- c(rep("Mono", 12L * 12L), rep("NK", sum(nk_cells)))
    genes <- paste0("G", 1:60)
    gene_mean <- exp(seq(log(0.5), log(40), length.out = length(genes)))
    counts <- matrix(
        stats::rnbinom(length(genes) * length(donor), mu = gene_mean,
            size = 4),
        nrow = length(genes),
        dimnames = list(genes, paste0("cell", seq_along(donor))))
    sce <- SingleCellExperiment::SingleCellExperiment(
        assays = list(counts = counts),
        colData = S4Vectors::DataFrame(donor_id = donor,
            cell_type = celltype))
    age <- round(stats::runif(12L, 25, 70))
    exp_mat <- cbind(E_bin = rep(c(0, 1), each = 6L),
        E_cont = round(stats::rnorm(12L), 3), E_flat = 1, age = age,
        age2 = 2 * age)
    rownames(exp_mat) <- donors
    build_scee(sce, exp_mat, sample_col = "donor_id")
}

## Twelve donors with twelve monocytes each. D01 to D04 also have twelve
## cells of the rare type and D01 to D03 twelve cells of the tiny type, so
## that Tiny has three donors, as many as a design of an exposure and one
## covariate has columns: that design has one residual degree of freedom in
## Rare and none in Tiny.
.make_residual_df_scee <- function() {
    withr::local_seed(20261218)
    donors <- sprintf("D%02d", 1:12)
    rare_cells <- ifelse(donors %in% c("D01", "D02", "D03", "D04"), 12L, 0L)
    tiny_cells <- ifelse(donors %in% c("D01", "D02", "D03"), 12L, 0L)
    donor <- c(rep(donors, each = 12L), rep(donors, times = rare_cells),
        rep(donors, times = tiny_cells))
    celltype <- c(rep("Mono", 12L * 12L), rep("Rare", sum(rare_cells)),
        rep("Tiny", sum(tiny_cells)))
    genes <- paste0("G", 1:60)
    gene_mean <- exp(seq(log(0.5), log(40), length.out = length(genes)))
    counts <- matrix(
        stats::rnbinom(length(genes) * length(donor), mu = gene_mean,
            size = 4),
        nrow = length(genes),
        dimnames = list(genes, paste0("cell", seq_along(donor))))
    sce <- SingleCellExperiment::SingleCellExperiment(
        assays = list(counts = counts),
        colData = S4Vectors::DataFrame(donor_id = donor,
            cell_type = celltype))
    exp_mat <- cbind(E_cont = round(stats::rnorm(12L), 3),
        age = round(stats::runif(12L, 25, 70)))
    rownames(exp_mat) <- donors
    build_scee(sce, exp_mat, sample_col = "donor_id")
}

.run_with_warnings <- function(code) {
    warnings <- character()
    value <- withCallingHandlers(code, warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
    })
    list(value = value, warnings = warnings)
}

.design_check_methods <- c("edgeR", "DESeq2", "voom_dream")

test_that("every backend skips a cell type with too few donors in a group", {
    skip_if_not_installed("DESeq2")
    skip_if_not_installed("variancePartition")
    scee <- .make_design_check_scee()
    for (method in .design_check_methods) {
        run <- .run_with_warnings(suppressMessages(
            run_sc_exwas(scee, exposure = "E_bin", method = method)))
        expect_true(paste("Skipping NK: binary exposure group has fewer",
            "than 5 complete donors.") %in% run$warnings)
        expect_identical(unique(run$value$celltype), "Mono")
        expect_identical(names(S4Vectors::metadata(run$value)$diagnostics),
            "Mono")
        expect_identical(
            S4Vectors::metadata(run$value)$parameters$min_group_donors, 5L)
        ## with a lower threshold NK is fitted, with its three exposed donors
        lower <- suppressWarnings(suppressMessages(run_sc_exwas(scee,
            exposure = "E_bin", method = method, min_group_donors = 3L)))
        expect_setequal(unique(lower$celltype), c("Mono", "NK"))
        expect_identical(unique(lower$n_exposed[lower$celltype == "NK"]), 3L)
        expect_identical(
            S4Vectors::metadata(lower)$parameters$min_group_donors, 3L)
    }
})

test_that("every backend skips a cell type whose exposure does not vary", {
    skip_if_not_installed("DESeq2")
    skip_if_not_installed("variancePartition")
    scee <- .make_design_check_scee()
    for (method in .design_check_methods) {
        run <- .run_with_warnings(suppressMessages(
            run_sc_exwas(scee, exposure = "E_flat", method = method)))
        expect_identical(nrow(run$value), 0L)
        expect_true(all(paste0("Skipping ", c("Mono", "NK"),
            ": the exposure is not identifiable.") %in% run$warnings))
        expect_length(S4Vectors::metadata(run$value)$diagnostics, 0L)
    }
})

test_that("every backend drops a collinear covariate and says so", {
    skip_if_not_installed("DESeq2")
    skip_if_not_installed("variancePartition")
    scee <- .make_design_check_scee()
    dropped <- paste0(c("Mono", "NK"), ": covariate column(s) age2 dropped ",
        "from the design as collinear with the other terms; the test is not ",
        "adjusted for them.")
    for (method in .design_check_methods) {
        run <- .run_with_warnings(suppressMessages(run_sc_exwas(scee,
            exposure = "E_cont", covariates = c("age", "age2"),
            method = method)))
        expect_true(all(dropped %in% run$warnings))
        ## the fit is that of the design without the dropped column
        adjusted <- suppressWarnings(suppressMessages(run_sc_exwas(scee,
            exposure = "E_cont", covariates = "age", method = method)))
        expect_gt(nrow(adjusted), 0L)
        expect_identical(as.data.frame(run$value), as.data.frame(adjusted))
        diagnostics <- S4Vectors::metadata(run$value)$diagnostics
        expect_setequal(names(diagnostics), c("Mono", "NK"))
        for (celltype in names(diagnostics)) {
            expect_identical(diagnostics[[celltype]]$design_columns,
                c("(Intercept)", "exposure", "age"))
            expect_identical(diagnostics[[celltype]]$dropped_design_columns,
                "age2")
        }
        ## and nothing is dropped from a design without collinear columns
        mono <- S4Vectors::metadata(adjusted)$diagnostics$Mono
        expect_identical(mono$dropped_design_columns, character())
    }
})

test_that("only the edgeR backend requires residual degrees of freedom", {
    skip_if_not_installed("DESeq2")
    skip_if_not_installed("variancePartition")
    scee <- .make_residual_df_scee()
    insufficient <- "Skipping Rare: insufficient residual degrees of freedom."
    ## Rare has four donors and a design of three columns
    edger <- .run_with_warnings(suppressMessages(run_sc_exwas(scee,
        exposure = "E_cont", covariates = "age", min_donors = 4L,
        celltypes = c("Mono", "Rare"))))
    expect_true(insufficient %in% edger$warnings)
    expect_identical(unique(edger$value$celltype), "Mono")
    expect_identical(names(S4Vectors::metadata(edger$value)$diagnostics),
        "Mono")
    for (method in c("DESeq2", "voom_dream")) {
        run <- .run_with_warnings(suppressMessages(run_sc_exwas(scee,
            exposure = "E_cont", covariates = "age", min_donors = 4L,
            celltypes = c("Mono", "Rare"), method = method)))
        expect_false(insufficient %in% run$warnings, info = method)
        expect_true("Rare" %in% run$value$celltype, info = method)
        expect_identical(
            unique(run$value$n_donors[run$value$celltype == "Rare"]), 4L,
            info = method)
    }
})

test_that("a saturated design is an error of the DESeq2 and voom backends", {
    skip_if_not_installed("DESeq2")
    skip_if_not_installed("variancePartition")
    scee <- .make_residual_df_scee()
    ## Tiny has three donors, as many as the design has columns
    edger <- .run_with_warnings(suppressMessages(run_sc_exwas(scee,
        exposure = "E_cont", covariates = "age", min_donors = 3L,
        celltypes = "Tiny")))
    expect_true("Skipping Tiny: insufficient residual degrees of freedom." %in%
        edger$warnings)
    expect_identical(nrow(edger$value), 0L)
    for (method in c("DESeq2", "voom_dream")) {
        expect_error(
            suppressWarnings(suppressMessages(run_sc_exwas(scee,
                exposure = "E_cont", covariates = "age", min_donors = 3L,
                celltypes = "Tiny", method = method))),
            "failed for cell type 'Tiny'", fixed = TRUE)
    }
})

test_that("the Description names the design checks of the backends", {
    description <- read.dcf(system.file("DESCRIPTION",
        package = "exposomeSC"), fields = "Description")[1L, 1L]
    description <- gsub("[[:space:]]+", " ", description)
    ## the backends share the checks the tests above make for each of them,
    ## and the residual-degrees-of-freedom check is the edgeR backend's own;
    ## the names of the checks are matched, not the wording around them
    for (check in c("identifiability", "collinearity",
            "residual degrees of freedom")) {
        expect_match(description, check, fixed = TRUE)
    }
})

test_that("min_group_donors is checked for every backend", {
    scee <- .make_design_check_scee()
    for (method in .design_check_methods) {
        expect_error(
            run_sc_exwas(scee, exposure = "E_bin", method = method,
                min_group_donors = 1L),
            "min_group_donors must be one integer >= 2")
    }
})
