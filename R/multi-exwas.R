# R/multi-exwas.R
# Batch ExWAS across multiple exposures

#' @include AllClasses.R
#' @include AllGenerics.R
#' @include sc-exwas.R
#' @importFrom stats p.adjust
NULL

#' Test several exposures in turn, with one adjustment across them
#'
#' Runs \code{\link{run_sc_exwas}} for each exposure, one at a time, and
#' combines the results with one Benjamini-Hochberg adjustment over the tests
#' of all exposures, cell types and genes.
#'
#' @param x A \code{\linkS4class{SingleCellExposomeExperiment}}. Each
#'   cell's donor is read from the \code{colData} column named by
#'   \code{\link{sampleColumn}(x)}. The \code{"counts"} assay must hold raw
#'   counts; a warning, given once for the call, gives the share of its
#'   entries that are not whole numbers.
#' @param exposures Character vector. Exposure names to test.
#'   Default: all exposures in \code{exposureData} except the
#'   \code{covariates}.
#' @param celltype_col Character. \code{colData} column with cell type
#'   labels. Default \code{"cell_type"}.
#' @param covariates Character vector (optional). Columns of
#'   \code{exposureData} adjusted for in every model; they are not tested
#'   as exposures, and listing one in \code{exposures} is an error.
#' @param min_cells Integer. Default 10.
#' @param min_donors Integer. Default 5.
#' @param filter_genes Logical. Default TRUE.
#' @param ... Further arguments of \code{run_sc_exwas}, such as
#'   \code{method}, \code{celltypes} or \code{on_error}. An argument that
#'   \code{run_sc_exwas} does not accept is an error.
#'
#' @return A \code{DataFrame} with all results combined and
#'   \code{padj_all}, the Benjamini-Hochberg adjustment over all exposures,
#'   cell types and genes; \code{padj} and \code{padj_global} are those of
#'   each exposure's own \code{run_sc_exwas} result and adjust within that
#'   exposure only. The \code{se} and
#'   \code{statistic} fields retain the selected backend's semantics: edgeR QL
#'   has numeric-\code{NA} coefficient standard errors and a signed square-root
#'   QL F statistic, whereas DESeq2 and voom-dream return their coefficient
#'   standard errors with Wald and moderated t statistics, respectively.
#'   The columns are those of \code{\link{run_sc_exwas}} followed by
#'   \code{padj_all}; \code{metadata(result)$per_exposure} keeps the
#'   \code{metadata()} (parameters and diagnostics) of each exposure's
#'   \code{run_sc_exwas} result.
#'
#' @details
#' If \code{run_sc_exwas} stops for one of the exposures, the call stops
#' too, with an error that names the exposure, instead of leaving that
#' exposure out of \code{padj_all}. This includes an error of the backend
#' while it fits one cell type for that exposure. A cell type that
#' \code{run_sc_exwas} skips for an exposure with a warning, for example
#' for too few donors with complete data, adds no tests to \code{padj_all};
#' the diagnostics in \code{metadata(result)$per_exposure} list the cell
#' types fitted for each exposure.
#'
#' With \code{on_error = "skip"}, a cell type for which the backend fails
#' is left out for that exposure with a warning, and \code{padj_all} covers
#' the fitted tests only. The cell types left out and the backend's messages
#' are in the \code{failed_celltypes} element of that exposure's entry in
#' \code{metadata(result)$per_exposure}.
#'
#' \code{padj_all} adjusts the p-values of the separate fits as one family.
#' The tests of different exposures on the same donors use the same counts
#' and are dependent; the Benjamini-Hochberg procedure keeps its bound under
#' some kinds of dependence but not under all, and which kind holds here has
#' not been shown. The details of \code{\link{run_sc_exwas}} say what its
#' p-values and their adjustments assume.
#'
#' The steps that do not depend on the exposure are done once and reused
#' for the other exposures: the raw counts of each cell type are summed by
#' donor once in the call, and the expression filter and the library sizes
#' (the complete-transcriptome library sizes and TMM factors of the edgeR
#' backend, the DESeq2 size factors, or the TMM factors of the voom-dream
#' backend) once for each cell type and set of donors. An exposure that is
#' missing for some donors leaves them out, and the filter and library
#' sizes of the remaining donors are computed anew, unless an earlier
#' exposure had the same donors. With \code{filter_method = "filterByExpr"}
#' the edgeR filter uses the design, so it and the TMM factors are computed
#' for each exposure.
#' The results are those of separate \code{run_sc_exwas} calls. The
#' pseudobulk counts of every cell type are kept until the call ends, so
#' the call needs more memory than one \code{run_sc_exwas} call. The values
#' of the \code{"counts"} assay are checked once, at the start.
#'
#' @concept pseudobulk
#' @concept differential expression
#' @concept exposome
#' @concept ExWAS
#' @concept cell type
#' @export
#' @examples
#' library(SingleCellExperiment); library(S4Vectors)
#' set.seed(1)
#' counts <- matrix(rpois(5000, 8), nrow = 50,
#'     dimnames = list(paste0("G", 1:50), paste0("c", 1:100)))
#' sce <- SingleCellExperiment(assays = list(counts = counts),
#'     colData = DataFrame(cell_id = paste0("c", 1:100),
#'         donor_id = rep(paste0("D", 1:5), each = 20),
#'         cell_type = rep(c("Mono", "NK"), 50)))
#' exp_mat <- matrix(rnorm(15), nrow = 5,
#'     dimnames = list(paste0("D", 1:5), c("E1", "E2", "E3")))
#' scee <- build_scee(sce, exp_mat, sample_col = "donor_id")
#' multi <- run_multi_exwas(scee,
#'     exposures = c("E1", "E2"),
#'     celltype_col = "cell_type",
#'     min_cells = 5L, min_donors = 3L)
#' head(multi)
run_multi_exwas <- function(x, exposures = NULL,
                             celltype_col = "cell_type",
                             covariates = NULL,
                             min_cells = 10L,
                             min_donors = 5L,
                             filter_genes = TRUE, ...) {
    stopifnot(is(x, "SingleCellExposomeExperiment"))
    extra_names <- ...names()
    if (...length() && (is.null(extra_names) || any(!nzchar(extra_names)))) {
        stop("Arguments passed through ... to run_sc_exwas() must be named.")
    }
    unknown <- setdiff(extra_names, .run_sc_exwas_passthrough)
    if (length(unknown)) {
        stop("Unused argument(s) in run_multi_exwas(): ",
             paste(unknown, collapse = ", "), ".")
    }

    if (is.null(exposures)) {
        exposures <- setdiff(exposureVariables(x), covariates)
        if (!length(exposures))
            stop("Every column of exposureData(x) is listed in covariates; ",
                "no exposure is left to test.")
    }
    if (!is.character(exposures) || !length(exposures) ||
            anyNA(exposures) || any(!nzchar(exposures)) ||
            anyDuplicated(exposures)) {
        stop(
            "exposures must be a non-empty character vector of unique, ",
            "non-missing exposure names."
        )
    }

    exp_data <- exposureData(x)
    missing <- setdiff(exposures, colnames(exp_data))
    if (length(missing) > 0) {
        stop("Exposures not found: ",
             paste(missing, collapse = ", "))
    }
    ## a covariate tested as an exposure is adjusted for itself
    overlap <- intersect(exposures, covariates)
    if (length(overlap)) {
        overlap_names <- paste(overlap, collapse = ", ")
        stop("A covariate cannot also be tested as an exposure: ",
            overlap_names, ".")
    }

    ## the values of the counts assay are checked once for the call; within
    ## the scan, run_sc_exwas() does not check them again for each exposure
    if ("counts" %in% SummarizedExperiment::assayNames(x)) {
        .check_count_values(SummarizedExperiment::assay(x, "counts"))
    }
    previous_scan <- .sc_exwas_scan_state$scan
    .sc_exwas_scan_state$scan <- .new_sc_exwas_scan(x, celltype_col)
    on.exit(.sc_exwas_scan_state$scan <- previous_scan, add = TRUE)
    all_results <- stats::setNames(vector("list", length(exposures)),
                                   exposures)
    run_metadata <- all_results
    for (exp_name in exposures) {
        message("Running sc-ExWAS for: ", exp_name)
        ## A failed exposure stops the call: leaving it out would shrink the
        ## family that padj_all adjusts over. The same holds for a cell type
        ## for which the backend fails, unless on_error = "skip" is passed on
        res <- tryCatch(
            run_sc_exwas(x,
                exposure = exp_name,
                celltype_col = celltype_col,
                covariates = covariates,
                min_cells = min_cells,
                min_donors = min_donors,
                filter_genes = filter_genes, ...),
            error = function(e) {
                stop("run_sc_exwas() failed for exposure '", exp_name,
                    "': ", conditionMessage(e), call. = FALSE)
            })
        required <- c(
            "gene", "celltype", "log2FC", "se", "statistic",
            "pvalue", "exposure"
        )
        missing_result_fields <- setdiff(required, colnames(res))
        if (length(missing_result_fields)) {
            stop(
                "run_sc_exwas returned an incompatible result schema; ",
                "missing: ",
                paste(missing_result_fields, collapse = ", "),
                "."
            )
        }
        if (nrow(res) &&
                !all(as.character(res$exposure) == exp_name)) {
            stop("run_sc_exwas returned an incorrect exposure label.")
        }
        run_metadata[[exp_name]] <- S4Vectors::metadata(res)
        if (nrow(res) > 0) {
            all_results[[exp_name]] <- as.data.frame(res)
        }
    }
    all_results <- Filter(Negate(is.null), all_results)

    if (length(all_results) == 0) {
        out <- .sc_exwas_empty_frame()
        out$padj_all <- numeric()
    } else {
        out <- do.call(rbind, unname(all_results))
        rownames(out) <- NULL
        out$padj_all <- p.adjust(out$pvalue, method = "BH")
        out <- S4Vectors::DataFrame(out, check.names = FALSE)
    }
    S4Vectors::metadata(out)$per_exposure <- Filter(Negate(is.null),
                                                    run_metadata)
    out
}

# The scan of run_multi_exwas(). While it runs, the run_sc_exwas() calls for
# the same object and cell-type column find the scan through
# .sc_exwas_inputs(), and each step that does not depend on the exposure is
# computed once with .scan_value(): the pseudobulk of a cell type, and the
# expression filter and library sizes of a cell type and set of donors. An
# exposure whose missing values leave out other donors has its own set of
# donors, and its values are computed anew. Outside run_multi_exwas() no
# scan is open, and every value is computed for the call.
.sc_exwas_scan_state <- new.env(parent = emptyenv())

.new_sc_exwas_scan <- function(x, celltype_col) {
    scan <- new.env(parent = emptyenv())
    scan$object <- x
    scan$celltype_col <- celltype_col
    scan$values <- list()
    scan
}

# The open scan if it is one of x and celltype_col, else NULL. identical()
# returns at once for the object that run_multi_exwas() passes on.
.current_sc_exwas_scan <- function(x, celltype_col) {
    scan <- .sc_exwas_scan_state$scan
    if (is.null(scan) || !identical(scan$celltype_col, celltype_col) ||
            !identical(scan$object, x)) {
        return(NULL)
    }
    scan
}

# The value of compute() stored in the scan under `key`, a list of
# everything the value depends on; computed and stored on first use. Without
# a scan, compute() is called each time.
.scan_value <- function(scan, key, compute) {
    if (is.null(scan)) {
        return(compute())
    }
    for (entry in scan$values) {
        if (identical(entry$key, key)) {
            return(entry$value)
        }
    }
    value <- compute()
    scan$values[[length(scan$values) + 1L]] <- list(key = key, value = value)
    value
}

# Arguments of the run_sc_exwas() method that run_multi_exwas() does not set
# itself. A test keeps this list equal to the method's formals.
.run_sc_exwas_passthrough <- c(
    "celltypes", "method", "min_group_donors", "filter_min_count",
    "filter_min_total_count", "filter_method", "filter_min_cpm",
    "filter_min_donors", "test_features", "robust", "on_error"
)
