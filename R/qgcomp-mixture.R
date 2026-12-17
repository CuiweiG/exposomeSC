# R/qgcomp-mixture.R
# Formal mixture analysis via quantile g-computation

#' @include AllClasses.R
#' @include utils.R
#' @importFrom stats as.formula
NULL

#' Formal mixture analysis via quantile g-computation
#'
#' Wraps \code{qgcomp::qgcomp.noboot()} or
#' \code{qgcomp::qgcomp.boot()} on pseudobulk data for
#' cell-type-specific exposure mixture analysis. Unlike
#' \code{\link{run_sc_mixture}} (simplified screening), it
#' reports a confidence interval and p-value for the overall
#' mixture effect and, without bootstrapping, the positive and
#' negative exposure weights estimated by \pkg{qgcomp}.
#'
#' @param x A \code{\linkS4class{SingleCellExposomeExperiment}}. Each
#'   cell's donor is read from the \code{colData} column named by
#'   \code{\link{sampleColumn}(x)}. The \code{"counts"} assay must hold raw
#'   counts; a warning gives the share of its entries that are not whole
#'   numbers.
#' @param exposures Character vector. Exposure variable names, distinct.
#'   Each name must be a syntactic R name (see
#'   \code{\link[base]{make.names}}) because it goes into the model formula,
#'   and cannot be \code{.}, \code{...} or a name such as \code{..1}, which
#'   R reads specially there.
#'   The names \code{y}, \code{weights} and \code{id__} cannot be used: the
#'   response is called \code{y}, and \pkg{qgcomp} adds columns called
#'   \code{weights} and \code{id__} to the model data. With
#'   \code{bootstrap = FALSE} a name cannot contain \code{_q} either, which
#'   \pkg{qgcomp} removes from the names of the weights it returns.
#' @param celltype Character. Target cell type.
#' @param celltype_col Character. \code{colData} column with cell type
#'   labels. Default \code{"cell_type"}.
#' @param target_genes Character vector (optional). Genes to
#'   summarise. Default: top 20 most variable.
#' @param covariates Character vector (optional). Columns of
#'   \code{exposureData}; an unknown name is an error, and so is an
#'   exposure listed here. Names must be syntactic and cannot be \code{y},
#'   \code{weights}, \code{id__}, \code{.}, \code{...} or a name such as
#'   \code{..1}, as for \code{exposures}.
#' @param q Integer. Number of quantile bins. Default 4.
#' @param bootstrap Logical. If \code{TRUE}, use
#'   \code{qgcomp.boot()} for bootstrap confidence intervals.
#'   Default \code{FALSE} (faster; a t interval on the residual degrees
#'   of freedom, see Details).
#' @param B Integer. Number of bootstrap replicates (only if
#'   \code{bootstrap = TRUE}). Default 200.
#' @param min_cells Integer. Default 10.
#'
#' @return A one-row \code{DataFrame} with columns \code{celltype},
#'   \code{mixture_effect} (the overall mixture effect \eqn{\psi}),
#'   \code{mixture_se}, \code{ci_lower} and \code{ci_upper} (95\%
#'   confidence interval for \eqn{\psi}), \code{mixture_pvalue} (for the
#'   interval and the p-value see Details),
#'   \code{n_donors}, \code{n_genes} and \code{method}
#'   (\code{"qgcomp.noboot"} or \code{"qgcomp.boot"}).
#'   \code{metadata(result)} holds:
#' \describe{
#'   \item{positive_weights}{Named numeric. Exposures that
#'     increase the response, with relative weights;
#'     \code{NULL} when \code{bootstrap = TRUE}, because
#'     \code{qgcomp.boot()} does not estimate weights.}
#'   \item{negative_weights}{Named numeric. Exposures that
#'     decrease the response; \code{NULL} when
#'     \code{bootstrap = TRUE}.}
#'   \item{target_genes}{The genes whose mean log-CPM is the response.}
#'   \item{fit}{The \code{qgcomp} model object (for
#'     plotting and further analysis).}
#' }
#'
#' @details
#' Quantile g-computation (Keil et al. 2020) estimates the
#' overall effect of jointly increasing all exposures by one
#' quantile, and without bootstrapping decomposes it into
#' positive and negative contributions. The weights are
#' interpretable only when the exposure effects are of a
#' similar shape (Keil et al. 2020).
#'
#' The pseudobulk response is the mean log-CPM of the target
#' genes over donors with complete exposure and covariate data.
#'
#' Without bootstrapping, \code{mixture_pvalue} is a two-sided t test of
#' \eqn{\psi} on the residual degrees of freedom of the fitted model, and
#' \code{ci_lower} and \code{ci_upper} are the matching t interval.
#' \code{qgcomp.noboot()} itself uses the null degrees of freedom minus the
#' number of exposures for its p-value, which leaves the covariates out, and
#' a normal interval; its own values are kept in
#' \code{metadata(result)$fit}. With \code{bootstrap = TRUE} the p-value
#' and the interval are those of \code{qgcomp.boot()}; the call stops when
#' \code{qgcomp.boot()} returns no p-value for \eqn{\psi}.
#'
#' \strong{Comparison with \code{run_sc_mixture}:}
#' \tabular{lll}{
#'   Feature \tab run_sc_mixture \tab run_mixture_qgcomp \cr
#'   CI for overall effect \tab No \tab Yes (t interval or bootstrap) \cr
#'   Pos/neg weights \tab No \tab Yes (without bootstrap) \cr
#'   P-value for overall effect \tab No \tab Yes \cr
#'   Speed \tab Fast \tab Moderate \cr
#'   Minimum n \tab 5 \tab 10+ recommended \cr
#' }
#'
#' @references
#' Keil AP et al. (2020). A quantile-based g-computation
#' approach to addressing the effects of exposure mixtures.
#' \emph{Environ Health Perspect} 128:047004.
#' \doi{10.1289/EHP5838}
#'
#' @export
#' @examples
#' # Requires the qgcomp package
#' library(SingleCellExperiment); library(S4Vectors)
#' set.seed(1)
#' counts <- matrix(rpois(5000, 8), nrow = 50,
#'     dimnames = list(paste0("G", 1:50), paste0("c", 1:100)))
#' sce <- SingleCellExperiment(assays = list(counts = counts),
#'     colData = DataFrame(cell_id = paste0("c", 1:100),
#'         donor_id = rep(paste0("D", 1:10), each = 10),
#'         cell_type = rep(c("Mono", "NK"), 50)))
#' exp_mat <- matrix(rnorm(30), nrow = 10,
#'     dimnames = list(paste0("D", 1:10), c("E1", "E2", "E3")))
#' scee <- build_scee(sce, exp_mat, sample_col = "donor_id")
#' if (requireNamespace("qgcomp", quietly = TRUE)) {
#'     mix <- run_mixture_qgcomp(scee,
#'         exposures = c("E1", "E2", "E3"),
#'         celltype = "Mono", celltype_col = "cell_type",
#'         min_cells = 3L)
#'     mix
#'     metadata(mix)$positive_weights
#'     metadata(mix)$negative_weights
#' }
run_mixture_qgcomp <- function(x, exposures, celltype,
                                celltype_col = "cell_type",
                                target_genes = NULL,
                                covariates = NULL,
                                q = 4L, bootstrap = FALSE,
                                B = 200L, min_cells = 10L) {
    stopifnot(is(x, "SingleCellExposomeExperiment"))
    celltype <- .single_name(celltype, "celltype")
    sample_col <- sampleColumn(x)

    if (!requireNamespace("qgcomp", quietly = TRUE))
        stop("Package 'qgcomp' is required. ",
             "Install it with install.packages('qgcomp').")

    exp_data <- exposureData(x)
    missing_exp <- setdiff(exposures, colnames(exp_data))
    if (length(missing_exp) > 0)
        stop("Exposures not found: ",
             paste(missing_exp, collapse = ", "))
    .check_formula_names(exposures, "exposure")
    ## y is the response, and qgcomp adds the columns weights and id__ to the
    ## model data, overwriting a variable of either name
    reserved <- c("y", "weights", "id__")
    .check_reserved_names(exposures, "exposure", reserved)
    ## qgcomp.noboot() removes every "_q" from the names of the weights it
    ## returns, so such an exposure would come back under another name
    renamed <- grep("_q", exposures, fixed = TRUE, value = TRUE)
    if (length(renamed) && !bootstrap) {
        stop("With bootstrap = FALSE an exposure name cannot contain '_q' (",
            paste0("'", renamed, "'", collapse = ", "), "): qgcomp removes ",
            "it from the names of the weights it returns. Rename the ",
            "variable in exposureData(x).", call. = FALSE)
    }

    cd <- SummarizedExperiment::colData(x)
    counts_mat <- .counts_assay(x)
    samples <- as.character(cd[[sample_col]])
    cell_types <- as.character(cd[[celltype_col]])

    pb_result <- .pseudobulk_aggregate(
        counts_mat, samples, cell_types, celltype,
        min_cells = min_cells)
    if (is.null(pb_result))
        stop("No valid donors for '", celltype, "'")

    covariates <- as.character(covariates)
    missing_cov <- setdiff(covariates, colnames(exp_data))
    if (length(missing_cov) > 0)
        stop("Covariates not found: ",
             paste(missing_cov, collapse = ", "))
    .check_mixture_exposures(exposures, covariates)
    .check_formula_names(covariates, "covariate")
    .check_reserved_names(covariates, "covariate", reserved)

    valid <- pb_result$valid_donors
    valid <- valid[stats::complete.cases(
        exp_data[valid, c(exposures, covariates), drop = FALSE])]
    if (length(valid) < 5L)
        stop("Need >= 5 donors with complete exposure data. Found: ",
             length(valid))

    log_cpm <- .log_cpm(pb_result$pb_mat)

    if (is.null(target_genes)) {
        gv <- apply(log_cpm, 1, stats::var)
        n_top <- min(20L, nrow(log_cpm))
        target_genes <- names(sort(gv,
            decreasing = TRUE))[seq_len(n_top)]
    }
    target_genes <- .match_target_genes(target_genes, rownames(log_cpm))
    if (length(target_genes) == 0)
        stop("No target genes found")

    ## Response: mean log-CPM across target genes
    y <- colMeans(log_cpm[target_genes, valid, drop = FALSE])

    ## Build data frame
    df <- data.frame(y = y)
    for (exp_name in exposures) {
        df[[exp_name]] <- exp_data[valid, exp_name]
    }
    for (cov in covariates) {
        df[[cov]] <- exp_data[valid, cov]
    }

    ## Build formula
    fml <- stats::reformulate(c(exposures, covariates), response = "y")

    ## Run qgcomp
    fit <- tryCatch({
        if (bootstrap) {
            qgcomp::qgcomp.boot(fml, data = df,
                expnms = exposures, q = q, B = B,
                family = stats::gaussian())
        } else {
            qgcomp::qgcomp.noboot(fml, data = df,
                expnms = exposures, q = q,
                family = stats::gaussian())
        }
    }, error = function(e) {
        stop("qgcomp failed: ", conditionMessage(e))
    })

    ## Extract results directly from qgcomp object
    mixture_effect <- fit$psi
    mixture_se <- sqrt(fit$var.psi)
    mixture_ci <- as.numeric(fit$ci)
    if (!bootstrap) {
        ## qgcomp.noboot() refers psi to t with df.null - length(exposures)
        ## degrees of freedom, which leaves the covariates out, and gives a
        ## normal interval; the p-value and the 95% interval here both use t
        ## on the residual df of the fitted model
        df_residual <- fit$fit$df.residual
        if (df_residual > 0) {
            mixture_pval <- 2 * stats::pt(abs(mixture_effect / mixture_se),
                df = df_residual, lower.tail = FALSE)
            mixture_ci <- mixture_effect +
                c(-1, 1) * stats::qt(0.975, df = df_residual) * mixture_se
        } else {
            ## no residual degrees of freedom: NaN, as qgcomp gives them
            mixture_pval <- NaN
            mixture_ci <- c(NaN, NaN)
        }
    } else {
        ## fit$pval follows fit$coef, whose first element is the intercept.
        ## No other p-value is put in its place when the installed qgcomp
        ## does not return the result in this form
        psi_index <- match("psi1", names(fit$coef))
        if (is.na(psi_index) || length(fit$pval) < psi_index) {
            stop("qgcomp.boot() of qgcomp ",
                as.character(utils::packageVersion("qgcomp")),
                " returned no p-value for the mixture effect (psi1).",
                call. = FALSE)
        }
        mixture_pval <- fit$pval[psi_index]
    }

    result <- S4Vectors::DataFrame(
        celltype = celltype,
        mixture_effect = unname(mixture_effect),
        mixture_se = unname(mixture_se),
        ci_lower = mixture_ci[1],
        ci_upper = mixture_ci[2],
        mixture_pvalue = unname(mixture_pval),
        n_donors = length(valid),
        n_genes = length(target_genes),
        method = if (bootstrap) "qgcomp.boot" else "qgcomp.noboot"
    )
    S4Vectors::metadata(result) <- list(
        positive_weights = fit$pos.weights,
        negative_weights = fit$neg.weights,
        target_genes = target_genes,
        fit = fit
    )
    result
}
