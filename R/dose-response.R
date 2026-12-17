# R/dose-response.R
# Nonlinear dose-response modelling at cell-type level

#' @include AllClasses.R
#' @include utils.R
#' @importFrom stats lm poly AIC BIC predict fitted
NULL

#' Cell-type-specific exposure dose-response analysis
#'
#' Fits linear and polynomial models of each gene's pseudobulk log-CPM on
#' one exposure within a cell type, by ordinary least squares and
#' optionally with covariates, and gives for each gene an F-test of
#' departure from linearity. Linear
#' exposure-response models are common, but some exposures,
#' such as endocrine-disrupting chemicals, show non-monotonic
#' dose responses (Vandenberg et al. 2012).
#'
#' @param x A \code{\linkS4class{SingleCellExposomeExperiment}}. Each
#'   cell's donor is read from the \code{colData} column named by
#'   \code{\link{sampleColumn}(x)}. The \code{"counts"} assay must hold raw
#'   counts; a warning gives the share of its entries that are not whole
#'   numbers.
#' @param exposure Character. Exposure variable name.
#' @param celltype Character. Target cell type.
#' @param celltype_col Character. \code{colData} column with cell type
#'   labels. Default \code{"cell_type"}.
#' @param target_genes Character vector (optional). Genes to
#'   test. Default: top 50 most variable genes.
#' @param max_degree Integer. Maximum polynomial degree to
#'   test. Default 3 (cubic). Higher values risk overfitting
#'   with small sample sizes.
#' @param min_cells Integer. Minimum cells per donor. Default 10.
#' @param covariates Character vector (optional). Donor-level columns of
#'   \code{exposureData(x)} adjusted for: each enters every model as a
#'   linear term. Listing the exposure here is an error. A covariate column
#'   that is collinear with the exposure and the other covariates is dropped
#'   with a warning; the numbers of donors needed, for the fit and for the
#'   cubic model, count the covariates given, a dropped one included. An
#'   exposure that does not vary among the donors in the fit, or varies too
#'   little relative to its size to be told apart from a constant, is an
#'   error, with or without covariates. Default \code{NULL}, no adjustment.
#'
#' @return A \code{DataFrame} with columns: gene, best_model
#'   ("linear", "quadratic", "cubic"), linear_coef, AIC_linear,
#'   AIC_best, p_nonlinear (F-test of \code{nonlinear_model}
#'   against the linear model), nonlinear_model, celltype,
#'   n_donors (donors with at least \code{min_cells} cells and a
#'   non-missing exposure and covariates; other donors are left out,
#'   with a message).
#'
#' @details
#' For each gene, the function fits:
#' \enumerate{
#'   \item \code{y ~ exposure} (linear)
#'   \item \code{y ~ poly(exposure, 2)} (quadratic)
#'   \item \code{y ~ poly(exposure, 3)} (cubic, if max_degree
#'     >= 3)
#' }
#' on pseudobulk log-CPM values. \code{best_model} is the model
#' with the lowest AIC and is descriptive.
#'
#' \code{p_nonlinear} is an F-test of the highest-degree
#' polynomial that could be fitted (cubic when
#' \code{max_degree = 3} and at least six donors are available,
#' otherwise quadratic) against the linear model. It is fixed in
#' advance and does not depend on the AIC selection, because
#' testing the model chosen by AIC would overstate the evidence
#' for nonlinearity. It is not adjusted for the number of genes tested.
#'
#' With \code{covariates}, each of the three models also has the
#' covariates as linear terms, so \code{linear_coef}, the AIC values and
#' \code{p_nonlinear} come from the adjusted models; the cubic model needs
#' six donors more than covariates. The function returns these per-gene
#' summaries of the fits and no fitted values, so no curve over the
#' exposure. As the covariates enter linearly, the slope, the shape of the
#' fit over the exposure and the test of nonlinearity do not depend on the
#' values at which the covariates are held. A covariate column that is
#' collinear with the exposure and the other covariates is dropped from
#' each model, with a warning, and the fits are not adjusted for it. An
#' exposure that does not vary among the donors in the fit, or varies too
#' little relative to its size to be told apart from a constant, is an
#' error, with or without covariates.
#'
#' @references
#' Vandenberg LN et al. (2012). Hormones and endocrine-
#' disrupting chemicals: low-dose effects and nonmonotonic
#' dose responses. \emph{Endocr Rev} 33:378-455.
#' \doi{10.1210/er.2011-1050}
#'
#' @export
#' @examples
#' library(SingleCellExperiment); library(S4Vectors)
#' set.seed(1)
#' counts <- matrix(rpois(5000, 8), nrow = 50,
#'     dimnames = list(paste0("G", 1:50), paste0("c", 1:100)))
#' sce <- SingleCellExperiment(assays = list(counts = counts),
#'     colData = DataFrame(cell_id = paste0("c", 1:100),
#'         donor_id = rep(paste0("D", 1:10), each = 10),
#'         cell_type = rep(c("Mono", "NK"), 50)))
#' exp_mat <- matrix(rnorm(20), nrow = 10,
#'     dimnames = list(paste0("D", 1:10), c("E1", "E2")))
#' scee <- build_scee(sce, exp_mat, sample_col = "donor_id")
#' dr <- run_dose_response(scee, exposure = "E1",
#'     celltype = "Mono", celltype_col = "cell_type",
#'     min_cells = 3L,
#'     max_degree = 2L)
#' head(dr)
run_dose_response <- function(x, exposure, celltype,
                               celltype_col = "cell_type",
                               target_genes = NULL,
                               max_degree = 3L,
                               min_cells = 10L,
                               covariates = NULL) {
    stopifnot(is(x, "SingleCellExposomeExperiment"))
    exposure <- .single_name(exposure, "exposure")
    celltype <- .single_name(celltype, "celltype")
    sample_col <- sampleColumn(x)
    max_degree <- min(max_degree, 3L)

    exp_data <- exposureData(x)
    if (!exposure %in% colnames(exp_data))
        stop("Exposure '", exposure, "' not found")
    covariates <- .check_dose_covariates(covariates, exposure, exp_data)
    n_covariates <- length(covariates)

    cd <- SummarizedExperiment::colData(x)
    counts_mat <- .counts_assay(x)
    samples <- as.character(cd[[sample_col]])
    cell_types <- as.character(cd[[celltype_col]])

    pb_result <- .pseudobulk_aggregate(
        counts_mat, samples, cell_types, celltype,
        min_cells = min_cells)

    if (is.null(pb_result))
        stop("Cell type '", celltype, "' not found or no ",
             "donors with >= ", min_cells, " cells")

    valid <- .donors_with_dose(exp_data, pb_result$valid_donors, exposure,
                               covariates)
    pb <- pb_result$pb_mat[, valid, drop = FALSE]

    ## Need enough donors for polynomial fitting
    min_needed <- max_degree + 2L + n_covariates
    if (length(valid) < min_needed) {
        with_covariates <- if (n_covariates) {
            paste0(" with ", n_covariates, " covariate(s)")
        }
        stop("Need >= ", min_needed, " donors with a non-missing exposure ",
            if (n_covariates) "and covariates ",
            "for degree-", max_degree, " polynomial", with_covariates,
            ". Found: ", length(valid))
    }

    log_cpm <- .log_cpm(pb)

    if (is.null(target_genes)) {
        gene_vars <- apply(log_cpm, 1, stats::var)
        n_top <- min(50L, nrow(pb))
        target_genes <- names(sort(gene_vars,
            decreasing = TRUE))[seq_len(n_top)]
    }
    target_genes <- .match_target_genes(target_genes, rownames(log_cpm))
    if (length(target_genes) == 0)
        stop("No target genes found in expression matrix")

    dose <- exp_data[valid, exposure]
    model_names <- c("linear", "quadratic", "cubic")[
        seq_len(max_degree)]
    covariate_frame <- .dose_covariate_frame(exp_data, valid, covariates)
    covariate_frame <- .identifiable_dose_covariates(
        dose, covariate_frame, covariates, celltype)
    ## each model with the covariates as linear terms
    dose_formula <- function(dose_term) {
        stats::reformulate(c(dose_term, names(covariate_frame)),
                           response = "y")
    }

    results <- lapply(target_genes, function(gene) {
        y <- log_cpm[gene, valid]
        df <- data.frame(y = y, dose = dose)
        if (ncol(covariate_frame)) df <- cbind(df, covariate_frame)

        fits <- list()
        aics <- numeric()

        ## Linear
        fits[["linear"]] <- tryCatch(
            lm(dose_formula("dose"), data = df),
            error = function(e) NULL)
        if (is.null(fits[["linear"]])) return(NULL)
        aics["linear"] <- AIC(fits[["linear"]])

        ## Quadratic. It and the cubic take powers of the exposure less its
        ## mean: they span the same models as raw powers, which lm() drops as
        ## collinear for an exposure that varies little around a large value
        if (max_degree >= 2L) {
            fits[["quadratic"]] <- tryCatch(
                lm(dose_formula("poly(dose - mean(dose), 2, raw = TRUE)"),
                   data = df),
                error = function(e) NULL)
            if (!is.null(fits[["quadratic"]]))
                aics["quadratic"] <- AIC(fits[["quadratic"]])
        }

        ## Cubic
        if (max_degree >= 3L && length(valid) >= 6L + n_covariates) {
            fits[["cubic"]] <- tryCatch(
                lm(dose_formula("poly(dose - mean(dose), 3, raw = TRUE)"),
                   data = df),
                error = function(e) NULL)
            if (!is.null(fits[["cubic"]]))
                aics["cubic"] <- AIC(fits[["cubic"]])
        }

        best <- names(which.min(aics))
        linear_coef <- coef(fits[["linear"]])["dose"]

        ## Pre-specified F-test: highest-degree fitted polynomial
        ## versus linear, independent of the AIC selection
        nonlinear_model <- intersect(c("cubic", "quadratic"),
                                     names(fits))[1]
        p_nonlinear <- NA_real_
        if (!is.na(nonlinear_model)) {
            f_test <- tryCatch(
                anova(fits[["linear"]], fits[[nonlinear_model]]),
                error = function(e) NULL)
            if (!is.null(f_test) && nrow(f_test) == 2)
                p_nonlinear <- f_test[2, "Pr(>F)"]
        }

        data.frame(
            gene = gene,
            best_model = best,
            linear_coef = as.numeric(linear_coef),
            AIC_linear = aics["linear"],
            AIC_best = min(aics),
            p_nonlinear = p_nonlinear,
            nonlinear_model = nonlinear_model,
            celltype = celltype,
            n_donors = length(valid),
            ## row.names = NULL: aics["linear"] would otherwise name the row
            row.names = NULL,
            stringsAsFactors = FALSE)
    })

    out <- do.call(rbind, Filter(Negate(is.null), results))
    if (is.null(out) || nrow(out) == 0) {
        return(S4Vectors::DataFrame(
            gene = character(), best_model = character(),
            linear_coef = numeric(), AIC_linear = numeric(),
            AIC_best = numeric(), p_nonlinear = numeric(),
            nonlinear_model = character(),
            celltype = character(), n_donors = integer()))
    }
    S4Vectors::DataFrame(out)
}

# Donors with a missing exposure or covariate cannot enter the dose-response
# fits. They are left out before the donor checks, so that the checks, the
# default gene screen and n_donors refer to the donors the models use.
# @keywords internal
# @noRd
.donors_with_dose <- function(exp_data, donors, exposure, covariates = NULL) {
    has_dose <- stats::complete.cases(
        exp_data[donors, c(exposure, covariates), drop = FALSE])
    if (!all(has_dose)) {
        if (length(covariates)) {
            message("[exposomeSC] Leaving ", sum(!has_dose), " donor(s) ",
                    "with a missing value of '", exposure, "' or of a ",
                    "covariate (", paste0("'", covariates, "'",
                                          collapse = ", "),
                    ") out of the fits.")
        } else {
            message("[exposomeSC] Leaving ", sum(!has_dose), " donor(s) ",
                    "with a missing '", exposure, "' value out of the fits.")
        }
    }
    donors[has_dose]
}

# Covariates of the dose-response fits: columns of exposureData(x) other than
# the exposure, each listed once. NULL becomes character().
# @keywords internal
# @noRd
.check_dose_covariates <- function(covariates, exposure, exp_data) {
    covariates <- as.character(covariates)
    missing_covariates <- setdiff(covariates, colnames(exp_data))
    if (length(missing_covariates))
        stop("Covariate(s) not found in exposureData: ",
             paste(missing_covariates, collapse = ", "))
    if (exposure %in% covariates)
        stop("The exposure must not also be listed as a covariate.")
    if (anyDuplicated(covariates))
        stop("Each covariate must be listed once.")
    covariates
}

# The covariates of the donors in the fits, as the columns .covariate1, ... of
# a data frame, so that their names cannot clash with the terms of a model.
# @keywords internal
# @noRd
.dose_covariate_frame <- function(exp_data, donors, covariates) {
    frame <- lapply(covariates, function(covariate) {
        as.numeric(exp_data[donors, covariate])
    })
    names(frame) <- sprintf(".covariate%d", seq_along(covariates))
    as.data.frame(frame)
}

# The covariate columns that leave the exposure identifiable. The covariates
# enter the dose-response models as linear terms, so the check is the one
# .sc_exwas_design() makes: the exposure needs a rank of its own, and a
# covariate column is kept only when it raises the rank. A covariate that is
# a linear function of the exposure is otherwise absorbed without a message:
# lm() returns the unadjusted fit and mgcv::gam() a smooth that is not
# identified. The exposure lacks a rank of its own when it does not vary
# among the donors, or varies so little relative to its size that qr() does
# not tell it apart from the intercept, so that check is made without
# covariates too.
# @keywords internal
# @noRd
.identifiable_dose_covariates <- function(dose, covariate_frame, covariates,
                                          celltype) {
    design_data <- data.frame(exposure = as.numeric(dose))
    ## the frame of no covariates has no rows either, so cbind() refuses it
    if (ncol(covariate_frame)) {
        design_data <- cbind(design_data, covariate_frame)
    }
    design_full <- stats::model.matrix(~ ., data = design_data)
    design <- .identifiable_design(design_full)
    if (is.null(design)) {
        stop("The exposure does not vary among the donors in the fit, or ",
             "varies too little relative to its size to be told apart from ",
             "a constant, so it is not identifiable.")
    }
    if (!ncol(covariate_frame)) {
        return(covariate_frame)
    }
    dropped <- setdiff(colnames(design_full), colnames(design))
    if (length(dropped)) {
        .warn_dropped_design(
            celltype, covariates[match(dropped, names(covariate_frame))]
        )
        covariate_frame <- covariate_frame[
            , setdiff(names(covariate_frame), dropped), drop = FALSE
        ]
    }
    covariate_frame
}
