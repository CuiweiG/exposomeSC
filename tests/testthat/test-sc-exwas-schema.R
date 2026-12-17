.make_backend_schema_scee <- function() {
    set.seed(20260712)
    donors <- paste0("D", seq_len(8L))
    cell_donors <- rep(donors, each = 10L)
    genes <- paste0("G", seq_len(20L))
    counts <- matrix(
        stats::rnbinom(
            length(genes) * length(cell_donors),
            mu = 20,
            size = 10
        ),
        nrow = length(genes),
        dimnames = list(genes, paste0("cell", seq_along(cell_donors)))
    )
    sce <- SingleCellExperiment::SingleCellExperiment(
        assays = list(counts = counts),
        colData = S4Vectors::DataFrame(
            donor_id = cell_donors,
            cell_type = "Mono"
        )
    )
    exposure <- matrix(
        rep(c(0, 1), each = 4L),
        ncol = 1L,
        dimnames = list(donors, "smoking")
    )
    build_scee(sce, exposure, sample_col = "donor_id")
}

test_that("backend result construction follows the current schema", {
    result <- .sc_exwas_result_frame(
        gene = c("G1", "G2"),
        celltype = "Mono",
        log2FC = c(0.5, -0.2),
        se = c(0.1, 0.2),
        statistic = c(5, -1),
        pvalue = c(0, 0.4),
        exposure = "smoking",
        n_donors = 20L,
        n_unexposed = 10L,
        n_exposed = 10L,
        min_cells = 12L,
        median_cells = 30,
        method = "test_backend"
    )

    expect_identical(
        colnames(result),
        c(
            "gene", "celltype", "log2FC", "se", "statistic", "pvalue",
            "pvalue_underflow_clamped", "padj", "logCPM", "exposure",
            "n_donors", "n_unexposed", "n_exposed", "min_cells",
            "median_cells", "method"
        )
    )
    expect_identical(result$pvalue_underflow_clamped, c(TRUE, FALSE))
    expect_equal(result$pvalue[[1L]], .Machine$double.xmin)
    expect_equal(
        result$padj,
        stats::p.adjust(result$pvalue, method = "BH")
    )
    expect_true(all(result$exposure == "smoking"))
})

test_that("DESeq2 backend emits the current result contract", {
    skip_if_not_installed("DESeq2")
    result <- suppressWarnings(run_sc_exwas(
        .make_backend_schema_scee(),
        exposure = "smoking",
        celltype_col = "cell_type",
        method = "DESeq2",
        min_cells = 5L,
        min_donors = 6L,
        ## four donors in each group
        min_group_donors = 4L,
        filter_genes = FALSE
    ))
    expect_gt(nrow(result), 0L)
    expect_true(all(c(
        "log2FC", "se", "statistic", "pvalue", "padj", "padj_global",
        "logCPM", "exposure", "method"
    ) %in% colnames(result)))
    expect_false(any(c(
        "log2FoldChange", "lfcSE", "stat"
    ) %in% colnames(result)))
    expect_true(all(result$method == "DESeq2_Wald"))
})

test_that("voom-dream backend emits the current result contract", {
    skip_if_not_installed("variancePartition")
    skip_if_not_installed("limma")
    result <- suppressWarnings(run_sc_exwas(
        .make_backend_schema_scee(),
        exposure = "smoking",
        celltype_col = "cell_type",
        method = "voom_dream",
        min_cells = 5L,
        min_donors = 6L,
        ## four donors in each group
        min_group_donors = 4L,
        filter_genes = FALSE
    ))
    expect_gt(nrow(result), 0L)
    expect_true(all(c(
        "log2FC", "se", "statistic", "pvalue", "padj", "padj_global",
        "logCPM", "exposure", "method"
    ) %in% colnames(result)))
    expect_false(any(c(
        "log2FoldChange", "lfcSE", "stat"
    ) %in% colnames(result)))
    expect_true(all(result$method == "voom_dream"))
})

test_that("backend result construction rejects malformed vectors", {
    arguments <- list(
        gene = c("G1", "G2"),
        celltype = "Mono",
        log2FC = c(0.5, -0.2),
        se = c(0.1, 0.2),
        statistic = c(5, -1),
        pvalue = c(0.01, 0.4),
        exposure = "smoking",
        n_donors = 20L,
        method = "test_backend"
    )
    bad_length <- arguments
    bad_length$se <- 0.1
    expect_error(
        do.call(.sc_exwas_result_frame, bad_length),
        "incompatible lengths"
    )

    bad_pvalue <- arguments
    bad_pvalue$pvalue <- c(-0.1, 0.4)
    expect_error(
        do.call(.sc_exwas_result_frame, bad_pvalue),
        "p-values"
    )
})

test_that("non-edgeR backends never ignore test_features", {
    empty <- methods::new("SingleCellExposomeExperiment")
    expect_error(
        run_sc_exwas(
            empty,
            exposure = "smoking",
            celltype_col = "cell_type",
            method = "DESeq2",
            test_features = "G1"
        ),
        "supported only by method='edgeR'"
    )
    expect_error(
        run_sc_exwas(
            empty,
            exposure = "smoking",
            celltype_col = "cell_type",
            method = "voom_dream",
            test_features = "G1"
        ),
        "supported only by method='edgeR'"
    )
})

test_that("run_gsea ranks by the named column only", {
    skip_if_not_installed("fgsea")
    genes <- paste0("G", seq_len(30))
    result <- data.frame(
        gene = genes,
        celltype = "Mono",
        exposure = "E1",
        statistic = seq(-3, 3, length.out = length(genes)),
        log2FC = rev(seq(-1, 1, length.out = length(genes))),
        label = "x"
    )
    gene_sets <- list(top = genes[21:30], bottom = genes[1:10])

    expect_error(
        run_gsea(result, gene_sets, rank_by = "stat", min_size = 5L),
        "rank_by must name a numeric column"
    )
    expect_error(
        run_gsea(result, gene_sets, rank_by = "label", min_size = 5L),
        "rank_by must name a numeric column"
    )
    expect_error(
        run_gsea(result, gene_sets, rank_by = c("statistic", "log2FC")),
        "single column name"
    )

    set.seed(20261030)
    by_statistic <- suppressWarnings(
        run_gsea(result, gene_sets, min_size = 5L, max_size = 20L)
    )
    set.seed(20261030)
    by_effect <- suppressWarnings(
        run_gsea(result, gene_sets, rank_by = "log2FC",
                 min_size = 5L, max_size = 20L)
    )
    nes <- function(x, pathway) x$NES[x$pathway == pathway]
    expect_gt(nes(by_statistic, "top"), 0)
    expect_lt(nes(by_effect, "top"), 0)
})

test_that("GSEA keeps exposure-specific hypothesis strata separate", {
    skip_if_not_installed("fgsea")
    genes <- paste0("G", seq_len(30))
    result <- rbind(
        data.frame(
            gene = genes,
            celltype = "Mono",
            exposure = "E1",
            statistic = seq(-3, 3, length.out = length(genes))
        ),
        data.frame(
            gene = genes,
            celltype = "Mono",
            exposure = "E2",
            statistic = rev(seq(-3, 3, length.out = length(genes)))
        )
    )
    gene_sets <- list(
        pathway_a = genes[1:10],
        pathway_b = genes[11:20]
    )

    set.seed(20260712)
    enrichment <- suppressWarnings(run_gsea(
        result,
        gene_sets,
        min_size = 5L,
        max_size = 20L
    ))
    expect_gt(nrow(enrichment), 0L)
    expect_setequal(unique(enrichment$exposure), c("E1", "E2"))
    expect_true(all(enrichment$celltype == "Mono"))
})

test_that("all backends share one result schema", {
    skip_if_not_installed("DESeq2")
    skip_if_not_installed("variancePartition")
    scee <- .make_backend_schema_scee()
    results <- lapply(c("edgeR", "DESeq2", "voom_dream"), function(method) {
        suppressWarnings(run_sc_exwas(
            scee,
            exposure = "smoking",
            celltype_col = "cell_type",
            method = method,
            min_cells = 5L,
            min_donors = 6L,
            min_group_donors = 4L,
            filter_min_donors = 4L,
            filter_genes = FALSE
        ))
    })
    names(results) <- c("edgeR", "DESeq2", "voom_dream")
    expected_se <- c(
        edgeR = "not_available_edgeR_QL",
        DESeq2 = "DESeq2_lfcSE",
        voom_dream = "limma_moderated_from_t"
    )
    expected_statistic <- c(
        edgeR = "signed_sqrt_qlf",
        DESeq2 = "wald_z",
        voom_dream = "moderated_t"
    )
    for (method in names(results)) {
        result <- results[[method]]
        expect_s4_class(result, "DataFrame")
        expect_gt(nrow(result), 0L)
        expect_identical(colnames(result), exposomeSC:::.sc_exwas_columns)
        expect_false(is.unsorted(result$padj_global))
        expect_equal(
            result$padj_global,
            stats::p.adjust(result$pvalue, method = "BH")
        )
        expect_true(all(is.finite(result$logCPM)))
        parameters <- S4Vectors::metadata(result)$parameters
        expect_identical(parameters$method, method)
        expect_identical(parameters$se_method, expected_se[[method]])
        expect_identical(parameters$statistic_type,
                         expected_statistic[[method]])
        expect_identical(parameters$schema_version, "exposomeSC_sc_exwas_v3")
        expect_true(length(parameters$backend_version) >= 1L)
        diagnostics <- S4Vectors::metadata(result)$diagnostics
        expect_identical(names(diagnostics), "Mono")
        expect_identical(diagnostics$Mono$n_donors, 8L)
        expect_identical(diagnostics$Mono$n_genes_tested, nrow(result))
    }
    ## the three backends test the same genes on these data
    expect_setequal(results$DESeq2$gene, results$voom_dream$gene)
})

test_that("parameters record the version of each package a backend calls", {
    skip_if_not_installed("DESeq2")
    skip_if_not_installed("variancePartition")
    scee <- .make_backend_schema_scee()
    versions <- function(packages) {
        stats::setNames(vapply(packages, function(package) {
            as.character(utils::packageVersion(package))
        }, character(1)), packages)
    }
    expected <- list(
        edgeR = versions(c("edgeR", "limma")),
        DESeq2 = versions(c("DESeq2", "edgeR", "limma")),
        voom_dream = versions(c("variancePartition", "edgeR", "limma"))
    )
    for (method in names(expected)) {
        result <- suppressWarnings(run_sc_exwas(
            scee,
            exposure = "smoking",
            celltype_col = "cell_type",
            method = method,
            min_cells = 5L,
            min_donors = 6L,
            min_group_donors = 4L,
            filter_min_donors = 4L,
            filter_genes = FALSE
        ))
        parameters <- S4Vectors::metadata(result)$parameters
        expect_identical(parameters$backend_version, expected[[method]])
    }
    ## the edgeR backend keeps its own record of the edgeR version
    expect_identical(parameters$method, "voom_dream")
    edger <- suppressWarnings(run_sc_exwas(scee, exposure = "smoking",
        min_cells = 5L, min_donors = 6L, min_group_donors = 4L,
        filter_min_donors = 4L, filter_genes = FALSE))
    expect_identical(S4Vectors::metadata(edger)$parameters$edger_version,
        as.character(utils::packageVersion("edgeR")))
})

test_that("no backend tests a gene without any count", {
    skip_if_not_installed("DESeq2")
    skip_if_not_installed("variancePartition")
    scee <- .make_backend_schema_scee()
    counts <- SummarizedExperiment::assay(scee, "counts")
    ## G7 has no count; G8 has counts in one donor only, so the default
    ## filters would leave it out as well
    counts["G7", ] <- 0L
    counts["G8", ] <- 0L
    counts["G8", 1L] <- 3L
    SummarizedExperiment::assay(scee, "counts") <- counts
    fit <- function(object, method) {
        suppressWarnings(run_sc_exwas(
            object,
            exposure = "smoking",
            celltype_col = "cell_type",
            method = method,
            min_cells = 5L,
            min_donors = 6L,
            min_group_donors = 4L,
            filter_min_donors = 4L,
            filter_genes = FALSE
        ))
    }
    for (method in c("edgeR", "DESeq2", "voom_dream")) {
        result <- fit(scee, method)
        ## with filter_genes = FALSE only the gene without counts is left out
        expect_setequal(result$gene, setdiff(rownames(scee), "G7"))
        diagnostics <- S4Vectors::metadata(result)$diagnostics$Mono
        expect_identical(diagnostics$filter_method, "nonzero")
        expect_identical(diagnostics$n_genes_input, 20L)
        expect_identical(diagnostics$n_genes_tested, 19L)
        ## and that gene does not change the results of the other genes
        reference <- fit(scee[rownames(scee) != "G7", ], method)
        expect_equal(as.data.frame(result), as.data.frame(reference))
    }
})

test_that("empty results from every backend keep the full schema", {
    skip_if_not_installed("DESeq2")
    skip_if_not_installed("variancePartition")
    scee <- .make_backend_schema_scee()
    for (method in c("edgeR", "DESeq2", "voom_dream")) {
        result <- suppressWarnings(run_sc_exwas(
            scee,
            exposure = "smoking",
            celltype_col = "cell_type",
            method = method,
            min_cells = 50L
        ))
        expect_identical(nrow(result), 0L)
        expect_identical(colnames(result), exposomeSC:::.sc_exwas_columns)
        expect_identical(
            S4Vectors::metadata(result)$parameters$method,
            method
        )
    }
})
