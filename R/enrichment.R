# R/enrichment.R
# Pathway enrichment on ExWAS results

#' @include AllClasses.R
#' @importFrom stats setNames
NULL

#' Gene set enrichment on sc-ExWAS results
#'
#' Runs fast gene set enrichment analysis (fgsea) on the
#' ranked gene list from \code{\link{run_sc_exwas}}, separately
#' for each cell type and exposure.
#'
#' @param exwas_result A \code{DataFrame} returned by
#'   \code{\link{run_sc_exwas}} or \code{\link{run_multi_exwas}}.
#' @param gene_sets A named list of character vectors, one gene set
#'   each. The genes are named as in the \code{gene} column of
#'   \code{exwas_result}, which holds the row names of the object that was
#'   analysed: Ensembl identifiers when the rows are Ensembl identifiers,
#'   symbols when they are symbols.
#' @param rank_by Character scalar naming the numeric column used to rank
#'   genes. Default \code{"statistic"}, whose scale depends on the sc-ExWAS
#'   backend: signed square-root QL F for edgeR, Wald statistic for DESeq2,
#'   and moderated t statistic for voom-dream. \code{"log2FC"} ranks by effect
#'   size; any other numeric column of \code{exwas_result} may be named.
#' @param min_size Integer. Minimum gene set size. Default 10.
#' @param max_size Integer. Maximum gene set size. Default 500.
#'
#' @return A \code{DataFrame} with the \code{fgsea} columns pathway,
#'   pval, padj (within cell type and exposure), log2err, ES, NES,
#'   size and leadingEdge (semicolon-separated), plus celltype,
#'   exposure and padj_global (Benjamini-Hochberg across all
#'   cell types and exposures).
#'
#' @details
#' This function requires the \code{fgsea} package
#' (Bioconductor). Gene sets can come from any source, for example from
#' MSigDB via \code{msigdbr::msigdbr()}, as long as they use the identifiers
#' of the result.
#'
#' Genes are ranked by the backend-specific association statistic (default)
#' within each cell type, then fgsea is run per cell type. For edgeR QL this is
#' the signed square root of the QL F statistic and is not a Wald z statistic.
#' Results are combined, with one Benjamini-Hochberg adjustment over all cell
#' types and exposures (\code{padj_global}).
#'
#' Ranking by the signed statistic preserves direction and
#' within-backend evidence ordering. Statistic magnitudes are not calibrated
#' for comparison across different backends; use
#' \code{rank_by = "log2FC"} when an effect-size ranking is the scientific
#' target.
#'
#' \code{fgsea} estimates p-values by Monte Carlo sampling, so they depend on
#' the random number generator state. \code{run_gsea()} runs \code{fgsea}
#' serially, so calling \code{set.seed()} beforehand makes them reproducible.
#' When a gene appears more than once in a stratum, its largest ranking value
#' is kept.
#'
#' @references
#' Korotkevich G et al. (2021). Fast gene set enrichment
#' analysis. \emph{bioRxiv}. \doi{10.1101/060012}
#'
#' Subramanian A et al. (2005). Gene set enrichment analysis.
#' \emph{PNAS} 102:15545-15550.
#' \doi{10.1073/pnas.0506580102}
#'
#' @export
#' @examples
#' set.seed(1)
#' genes <- paste0("G", 1:200)
#' exwas <- S4Vectors::DataFrame(gene = genes, celltype = "Mono",
#'     exposure = "PM2.5",
#'     statistic = c(stats::rnorm(20, mean = 3), stats::rnorm(180)))
#' gene_sets <- list(shifted = genes[1:20], random = sample(genes, 25))
#' if (requireNamespace("fgsea", quietly = TRUE)) {
#'     run_gsea(exwas, gene_sets, min_size = 10L)
#' }
run_gsea <- function(exwas_result, gene_sets,
                      rank_by = "statistic",
                      min_size = 10L,
                      max_size = 500L) {

    if (!requireNamespace("fgsea", quietly = TRUE))
        stop("Package 'fgsea' is required. ",
             "Install it with BiocManager::install('fgsea').")

    stopifnot(is.data.frame(exwas_result) ||
              is(exwas_result, "DataFrame"))
    stopifnot(is.list(gene_sets))

    res <- as.data.frame(exwas_result)

    if (!is.character(rank_by) || length(rank_by) != 1L || is.na(rank_by)) {
        stop("rank_by must be a single column name.")
    }
    if (!rank_by %in% colnames(res) || !is.numeric(res[[rank_by]])) {
        stop("rank_by must name a numeric column of exwas_result; '",
             rank_by, "' is not one.")
    }
    rank_column <- rank_by

    required <- c("gene", "celltype")
    missing <- setdiff(required, colnames(res))
    if (length(missing)) {
        stop(
            "exwas_result is missing required column(s): ",
            paste(missing, collapse = ", "),
            "."
        )
    }
    if (!"exposure" %in% colnames(res)) {
        res$exposure <- NA_character_
    }
    strata <- unique(res[, c("celltype", "exposure"), drop = FALSE])
    all_gsea <- vector("list", nrow(strata))

    for (stratum_index in seq_len(nrow(strata))) {
        ct <- strata$celltype[[stratum_index]]
        exposure <- strata$exposure[[stratum_index]]
        same_exposure <- if (is.na(exposure)) {
            is.na(res$exposure)
        } else {
            !is.na(res$exposure) & res$exposure == exposure
        }
        ct_res <- res[
            !is.na(res$celltype) & res$celltype == ct & same_exposure,
            ,
            drop = FALSE
        ]
        ct_res <- ct_res[!is.na(ct_res[[rank_column]]), ]

        if (nrow(ct_res) < 10) next

        ## Build ranked gene vector
        ranks <- setNames(ct_res[[rank_column]], ct_res$gene)
        ranks <- sort(ranks, decreasing = TRUE)
        ## Remove duplicates (keep first = highest rank)
        ranks <- ranks[!duplicated(names(ranks))]

        gsea_out <- tryCatch(
            fgsea::fgsea(pathways = gene_sets,
                         stats = ranks,
                         minSize = min_size,
                         maxSize = max_size,
                         BPPARAM = BiocParallel::SerialParam()),
            error = function(e) {
                warning("fgsea failed for ", ct, ": ",
                        conditionMessage(e), call. = FALSE)
                NULL
            })

        if (is.null(gsea_out) || nrow(gsea_out) == 0) next

        gsea_df <- as.data.frame(gsea_out)
        gsea_df$celltype <- ct
        gsea_df$exposure <- exposure

        ## Convert leadingEdge list to semicolon-separated
        gsea_df$leadingEdge <- vapply(
            gsea_out$leadingEdge,
            function(x) paste(x, collapse = ";"),
            character(1))

        all_gsea[[stratum_index]] <- gsea_df
    }
    all_gsea <- Filter(Negate(is.null), all_gsea)

    if (length(all_gsea) == 0) {
        return(S4Vectors::DataFrame(
            pathway = character(),
            celltype = character(),
            pval = numeric(),
            padj = numeric(),
            NES = numeric(),
            size = integer(),
            exposure = character(),
            leadingEdge = character()))
    }

    out <- do.call(rbind, all_gsea)
    ## One Benjamini-Hochberg adjustment over all cell types and exposures
    out$padj_global <- stats::p.adjust(out$pval, "BH")
    S4Vectors::DataFrame(out)
}
