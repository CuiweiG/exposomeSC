# tests/testthat/test-sc-exwas-reference.R
# run_sc_exwas() with the edgeR backend against the same analysis written out
# here from base R and the edgeR calls that ?run_sc_exwas documents.

## Sixteen donors with two cell types. D16 has six NK cells, fewer than
## min_cells, and D05 has no pm25 value. G59 has counts in three donors only,
## so the expression filter leaves out a gene that adds to the library sizes,
## and G60 has no count at all.
.make_reference_scee <- function() {
    withr::local_seed(20261217)
    donors <- sprintf("D%02d", 1:16)
    n_mono <- sample(12:30, 16, replace = TRUE)
    n_nk <- sample(12:30, 16, replace = TRUE)
    n_nk[16] <- 6L
    donor <- c(rep(donors, n_mono), rep(donors, n_nk))
    cell_type <- rep(c("Mono", "NK"), c(sum(n_mono), sum(n_nk)))
    smoking <- rep(c(0, 1), 8)
    pm25 <- round(stats::rnorm(16, 10, 3), 2)
    pm25[5] <- NA
    age <- round(stats::runif(16, 25, 70))
    gene_mean <- exp(stats::runif(60, log(0.05), log(20)))
    donor_effect <- exp(stats::rnorm(16, 0, 0.3))
    cell_donor <- match(donor, donors)
    mu <- outer(gene_mean, donor_effect[cell_donor])
    mu[1, cell_type == "Mono"] <- mu[1, cell_type == "Mono"] *
        2^smoking[cell_donor[cell_type == "Mono"]]
    mu[2, ] <- mu[2, ] * 2^(0.1 * (pm25[cell_donor] - 10))
    mu[2, is.na(mu[2, ])] <- gene_mean[2]
    counts <- matrix(stats::rnbinom(length(mu), mu = mu, size = 2),
        nrow = 60, dimnames = list(paste0("G", 1:60),
            paste0("cell", seq_along(donor))))
    counts["G59", ] <- 0L
    counts["G59", donor %in% donors[1:3]] <- 40L
    counts["G60", ] <- 0L
    sce <- SingleCellExperiment::SingleCellExperiment(
        assays = list(counts = counts),
        colData = S4Vectors::DataFrame(donor_id = donor,
            cell_type = cell_type))
    exposures <- cbind(smoking = smoking, pm25 = pm25, age = age)
    rownames(exposures) <- donors
    build_scee(sce, exposures, sample_col = "donor_id")
}

## The analysis as ?run_sc_exwas describes it, for one covariate: the raw
## counts of each donor and cell type summed with rowsum(), donors with at
## least min_cells cells and complete values, library sizes of the complete
## transcriptome, the fixed-support filter (min_cpm CPM in min_donors donors
## and a total of min_total_count), TMM factors of the kept genes on those
## library sizes, the design ~ exposure + covariate, glmQLFit(robust = TRUE,
## legacy = FALSE) and the QL F test of the exposure coefficient; BH within
## each cell type and across all of them.
.reference_edger_exwas <- function(scee, exposure, covariate, min_cells = 10,
                                   min_cpm = 1, min_donors = 5,
                                   min_total_count = 15) {
    counts <- as.matrix(SummarizedExperiment::assay(scee, "counts"))
    cells <- SummarizedExperiment::colData(scee)
    values <- exposureData(scee)
    tables <- list()
    library_sizes <- list()
    factors <- list()
    for (celltype in sort(unique(cells$cell_type))) {
        in_type <- cells$cell_type == celltype
        n_cells <- table(cells$donor_id[in_type])
        donors <- names(n_cells)[n_cells >= min_cells]
        donors <- donors[stats::complete.cases(
            values[donors, c(exposure, covariate), drop = FALSE])]
        used <- in_type & cells$donor_id %in% donors
        pseudobulk <- t(rowsum(t(counts[, used]), cells$donor_id[used]))
        pseudobulk <- pseudobulk[, donors]
        library_size <- colSums(pseudobulk)
        cpm <- sweep(pseudobulk, 2L, library_size, "/") * 1e6
        keep <- rowSums(cpm >= min_cpm) >= min_donors &
            rowSums(pseudobulk) >= min_total_count
        design <- cbind(1, values[donors, exposure], values[donors, covariate])
        colnames(design) <- c("(Intercept)", "exposure", covariate)
        y <- edgeR::DGEList(pseudobulk[keep, ], lib.size = library_size)
        y <- edgeR::normLibSizes(y, method = "TMM")
        fit <- edgeR::glmQLFit(y, design, robust = TRUE, legacy = FALSE)
        test <- edgeR::glmQLFTest(fit, coef = 2L)$table
        tables[[celltype]] <- data.frame(gene = rownames(test),
            celltype = celltype, log2FC = test$logFC, pvalue = test$PValue,
            padj = stats::p.adjust(test$PValue, method = "BH"),
            n_donors = length(donors))
        library_sizes[[celltype]] <- library_size
        factors[[celltype]] <- y$samples$norm.factors
    }
    table <- do.call(rbind, unname(tables))
    table$padj_global <- stats::p.adjust(table$pvalue, method = "BH")
    list(table = table, library_sizes = library_sizes, factors = factors)
}

## The two routes give the same tests, estimates and adjusted p-values.
.expect_reference <- function(fit, reference) {
    key <- function(table) paste(table$celltype, table$gene)
    result <- as.data.frame(fit)
    table <- reference$table
    expect_setequal(key(result), key(table))
    table <- table[match(key(result), key(table)), ]
    expect_equal(result$log2FC, table$log2FC, tolerance = 1e-10)
    for (column in c("pvalue", "padj", "padj_global")) {
        expect_lt(max(abs(log10(result[[column]]) - log10(table[[column]]))),
            1e-10)
    }
    expect_identical(result$n_donors, table$n_donors)
    diagnostics <- S4Vectors::metadata(fit)$diagnostics
    for (celltype in names(reference$library_sizes)) {
        expect_equal(diagnostics[[celltype]]$full_library_size,
            reference$library_sizes[[celltype]], tolerance = 1e-12)
        expect_equal(diagnostics[[celltype]]$normalisation_factors,
            reference$factors[[celltype]], tolerance = 1e-10)
    }
}

test_that("the edgeR backend is the documented analysis: binary exposure", {
    scee <- .make_reference_scee()
    result <- run_sc_exwas(scee, exposure = "smoking", covariates = "age")
    reference <- .reference_edger_exwas(scee, "smoking", "age")
    ## D16 has too few NK cells; both groups keep at least five donors
    expect_identical(sort(unique(reference$table$n_donors)), c(15L, 16L))
    expect_false("G59" %in% result$gene)
    .expect_reference(result, reference)
    expect_lt(min(result$padj_global), 0.05)
})

test_that("the edgeR backend is the documented analysis: continuous exposure", {
    scee <- .make_reference_scee()
    ## thresholds other than the defaults reach the filter in their places
    result <- run_sc_exwas(scee, exposure = "pm25", covariates = "age",
        min_cells = 12L, filter_min_cpm = 2000, filter_min_donors = 6L,
        filter_min_total_count = 40)
    reference <- .reference_edger_exwas(scee, "pm25", "age", min_cells = 12,
        min_cpm = 2000, min_donors = 6, min_total_count = 40)
    ## D05 has no pm25 value
    expect_false("D05" %in%
        S4Vectors::metadata(result)$diagnostics$Mono$donor_ids)
    expect_lt(length(unique(result$gene)), 58L)
    .expect_reference(result, reference)
})
