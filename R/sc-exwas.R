# R/sc-exwas.R
# Core: cell-type-specific exposome-wide association

#' @include AllClasses.R
#' @include AllGenerics.R
#' @include utils.R
#' @importFrom S4Vectors DataFrame
#' @importFrom SummarizedExperiment assay colData
#' @importFrom stats p.adjust as.formula
NULL

#' Pseudobulk test of one exposure in each cell type
#'
#' Performs pseudobulk differential expression analysis of one donor-level
#' exposure, continuous or binary, in each cell type. Aggregates
#' counts within each donor-celltype stratum to avoid
#' pseudoreplication, then uses an empirical-Bayes pseudobulk model for
#' inference. \code{\link{run_multi_exwas}} tests several exposures in turn.
#'
#' @param x A \code{\linkS4class{SingleCellExposomeExperiment}}. Each
#'   cell's donor is read from the \code{colData} column named by
#'   \code{\link{sampleColumn}(x)}. The \code{"counts"} assay must hold raw
#'   counts; a warning gives the share of its entries that are not whole
#'   numbers.
#' @param exposure Character. Name of the exposure variable
#'   (column in \code{exposureData}).
#' @param celltype_col Character. Column in \code{colData}
#'   containing cell type annotations. Default \code{"cell_type"}.
#' @param celltypes Character vector (optional). Which cell
#'   types to test. Default: all.
#' @param covariates Character vector (optional). Additional
#'   covariates from \code{exposureData}. A covariate cannot be called
#'   \code{"exposure"}, the name of the model's exposure term, or be the
#'   exposure itself, and each name must be a syntactic R name (see
#'   \code{\link[base]{make.names}}) because it goes into the model formula;
#'   \code{.}, \code{...} and names such as \code{..1}, which R reads
#'   specially there, cannot be used.
#' @param min_cells Integer. Minimum cells per donor-celltype
#'   stratum. Default 10.
#' @param min_donors Integer. Minimum donors per cell type.
#'   Default 5, and at least 3, for every backend. Cell types with
#'   fewer valid donors are skipped with a warning.
#' @param filter_genes Logical. If \code{TRUE} (default), filter
#'   low-expression genes before model fitting. The edgeR backend defaults to
#'   exposure-label-independent donor-support filtering; the DESeq2 and
#'   voom-dream backends retain genes detected in at least 20\% of donors.
#'   If \code{FALSE}, every backend leaves out, in each cell type, only the
#'   genes without any count in the donors analysed for it.
#' @param method Character. Backend for differential expression.
#'   \code{"edgeR"} (default) uses the edgeR v4 quasi-likelihood pipeline
#'   (see Details). \code{"DESeq2"} uses DESeq2 on aggregated counts.
#'   \code{"voom_dream"} uses variancePartition's
#'   \code{voomWithDreamWeights()} and \code{dream()} with precision
#'   weights from the mean-variance trend (Hoffman and Roussos 2021).
#'   It fits fixed effects only: pseudobulk data have one observation per
#'   donor and the model has no random effects, so \code{dream()} fits it
#'   with limma and the moderated t statistic uses the residual degrees of
#'   freedom. This backend does not use the \pkg{dreamlet} package.
#'   Standard errors, and so confidence intervals and
#'   \code{\link{run_meta_exwas}}, need \code{"voom_dream"} or
#'   \code{"DESeq2"}: the edgeR backend reports \code{se} as \code{NA}.
#' @param min_group_donors Integer. For a binary exposure, minimum complete
#'   donors required in each group, at least 2, for every backend. A cell
#'   type with fewer is skipped with a warning. Default 5.
#' @param filter_min_count Numeric. Minimum count passed to
#'   \code{edgeR::filterByExpr} when \code{filter_method = "filterByExpr"}.
#' @param filter_min_total_count Numeric. Minimum total pseudobulk count for
#'   either edgeR filtering method.
#' @param filter_method Character. edgeR expression-filtering rule.
#'   \code{"fixed_support"} (default) requires a fixed CPM threshold in a
#'   fixed number of independent donors and does not use exposure labels.
#'   \code{"filterByExpr"} retains the edgeR compatibility option.
#' @param filter_min_cpm Numeric. CPM threshold for
#'   \code{filter_method = "fixed_support"}. Default 1.
#' @param filter_min_donors Integer. Minimum number of independent donors
#'   meeting \code{filter_min_cpm}. Default 5.
#' @param test_features Optional character vector of feature identifiers that
#'   defines the reported hypothesis family. Library-size calculation,
#'   expression filtering, normalisation and dispersion estimation still use
#'   all available features; subsetting occurs only after model fitting. Every
#'   requested feature must pass the pre-specified expression filter in every
#'   tested cell type, otherwise the call fails rather than silently changing
#'   the requested hypothesis family. Currently supported only by the edgeR
#'   backend; other backends fail explicitly rather than ignoring it.
#' @param robust Logical. For the edgeR backend, moderate the
#'   quasi-likelihood dispersions with robust empirical Bayes
#'   (\code{glmQLFit(robust = TRUE)}). Default \code{TRUE}.
#' @param on_error Character. What to do when the backend stops with an error
#'   while it fits a cell type. \code{"stop"} (default) stops the call with
#'   an error that names the cell type and gives the backend's message.
#'   \code{"skip"} leaves the cell type out with a warning and records it in
#'   \code{metadata(result)$failed_celltypes}; \code{padj_global} then covers
#'   the fitted cell types only (see Details).
#' @param ... Must be empty. Any further argument is an error, so that a
#'   misspelled argument name cannot silently change the analysis.
#'
#' @return A \code{DataFrame} with one row per tested gene and cell type and
#'   the same columns, in the same order, for every backend: \code{gene},
#'   \code{celltype}, \code{log2FC}, \code{se}, \code{statistic},
#'   \code{pvalue}, \code{pvalue_underflow_clamped} (\code{TRUE} where a
#'   p-value of exactly zero was replaced by the smallest positive double),
#'   \code{padj} (BH within the cell type), \code{padj_global} (BH across all
#'   tested gene-by-cell-type hypotheses), \code{logCPM}, \code{exposure},
#'   \code{n_donors}, \code{n_unexposed} and \code{n_exposed} (group sizes
#'   when the exposure takes two values, otherwise \code{NA}),
#'   \code{min_cells} and \code{median_cells} (cells per donor in the
#'   cell type), and \code{method}. Rows are ordered by \code{padj_global},
#'   then \code{pvalue}.
#'
#'   \code{logCPM} is the average log2 count per million reported by the
#'   backend: edgeR's \code{logCPM} for the edgeR backend, the mean of the
#'   voom log-CPM values for voom-dream, and \code{edgeR::aveLogCPM()} of the
#'   filtered pseudobulk counts for DESeq2.
#'
#'   Uncertainty fields are backend-specific: edgeR QL reports \code{se} as
#'   numeric \code{NA} and \code{statistic} as the directional signed square
#'   root of the QL F statistic; DESeq2 reports its coefficient standard error
#'   and Wald statistic; voom-dream reports the moderated standard error
#'   (\code{|log2FC / t|}) and the moderated t statistic.
#'   \code{metadata(result)$parameters} records the settings, the backend,
#'   package versions (\code{backend_version}: those of edgeR and limma for
#'   every backend, with that of DESeq2 or variancePartition when that
#'   backend runs), \code{se_method} and \code{statistic_type};
#'   \code{metadata(result)$diagnostics} holds, for each fitted cell type,
#'   the donors used, the numbers of genes before and after filtering, the
#'   design columns and \code{dropped_design_columns}, the covariate columns
#'   left out of the design as collinear (each is also reported in a
#'   warning); for the edgeR backend also \code{residual_df}, the smallest
#'   adjusted residual degrees of freedom over the fitted genes
#'   (\code{df.residual.adj}). When \code{on_error = "skip"} has left out
#'   cell types, \code{metadata(result)$failed_celltypes} is a character
#'   vector of the backend's error messages, named by those cell types; the
#'   element is absent when the backend failed for none.
#'
#' @details
#' The pseudobulk approach aggregates single-cell counts
#' within each (donor x cell type) stratum, creating one
#' observation per donor per cell type. This treats cells from the same
#' donor as non-independent and removes the pseudoreplication that inflates
#' the Type I error rate of cell-level tests (Squair et al. 2021,
#' \emph{Nat Commun}). It does not by itself guarantee the error rate of the
#' donor-level tests, which rests on the model that the backend fits (see
#' below).
#' The pseudobulk counts that enter the models are available as
#' \code{SummarizedExperiment} objects from \code{\link{donor_pseudobulk}}.
#'
#' The exposure variable and specified covariates enter one donor-level design
#' matrix. The default edgeR backend fits the edgeR v4 quasi-likelihood
#' model, \code{glmQLFit(legacy = FALSE)}, which sets the negative-binomial
#' dispersion internally from the most highly expressed genes and moderates
#' the quasi-likelihood dispersions by empirical Bayes; the exposure
#' coefficient is tested with a quasi-likelihood F-test (Chen et al. 2025).
#' No separate \code{estimateDisp()} step is run. From edgeR 4.10.0 the
#' method no longer takes the negative-binomial dispersion from estimates
#' stored in the data, but it does use the average log-CPM stored there,
#' which \code{estimateDisp()} recomputes with its common dispersion; a fit
#' after \code{estimateDisp()} therefore differs slightly from this one. The
#' edgeR version and \code{legacy = FALSE} are recorded in
#' \code{metadata(result)$parameters}.
#' Complete-transcriptome library sizes are retained when expression
#' filtering or \code{test_features} restricts the reported hypothesis
#' family.
#'
#' \code{edgeR::glmQLFTest} does not return a coefficient standard error.
#' Consequently, the edgeR backend never reconstructs \code{se} from the ratio
#' of the log-fold change to the QL statistic. Its \code{statistic} field is a
#' directional ranking representation of the QL F statistic, not a Wald z or
#' t statistic, and must not be used to derive a coefficient confidence
#' interval. The edgeR result metadata records
#' \code{se_method = "not_available_edgeR_QL"} and
#' \code{statistic_type = "signed_sqrt_qlf"}.
#'
#' \strong{What is delegated and what is kept.} The raw counts of each
#' donor and cell type are summed with
#' \code{scrapper::aggregateAcrossCells()}, and the models are fitted by
#' \pkg{edgeR}, \pkg{DESeq2} or \pkg{variancePartition} and \pkg{limma}.
#' Four choices are made by \pkg{exposomeSC} itself, on purpose, because
#' they define which hypotheses are tested:
#' \enumerate{
#'   \item The exposure is a donor-level variable from
#'     \code{exposureData(x)}, continuous or binary, and enters the design
#'     matrix together with the covariates; cells are never grouped by
#'     exposure.
#'   \item With the default rules, gene filtering does not use the exposure.
#'     The default edgeR rule (\code{filter_method = "fixed_support"}) keeps
#'     genes with at least \code{filter_min_cpm} CPM in
#'     \code{filter_min_donors} donors, and the DESeq2 and voom-dream
#'     backends keep genes detected in at least 20\% of donors (and in at
#'     least two); which genes are tested then does not depend on the
#'     exposure values. With \code{filter_method = "filterByExpr"} the edgeR
#'     backend calls \code{edgeR::filterByExpr()} with the design matrix, as
#'     \code{scran::pseudoBulkDGE()} does for each label, so the exposure
#'     enters the filter through the design.
#'   \item In the edgeR backend the library sizes are the column sums of the
#'     complete pseudobulk transcriptome, computed before filtering, and are
#'     kept when filtering or \code{test_features} reduces the tested genes.
#'     The voom-dream backend computes library sizes from the retained genes
#'     and DESeq2 uses its own size factors.
#'   \item \code{padj_global} applies the Benjamini-Hochberg procedure once
#'     across all tested gene-by-cell-type hypotheses, next to the
#'     within-cell-type \code{padj}.
#' }
#'
#' \strong{Cell types left out and the family of \code{padj_global}.}
#' \code{padj_global} adjusts over the tests of the cell types that were
#' fitted, and \code{metadata(result)$diagnostics} has one entry for each of
#' them. A cell type that does not meet one of the requirements below is
#' skipped with a warning that gives the reason, and adds no tests to
#' \code{padj_global}. Each requirement is checked for a cell type before
#' that cell type's own model is fitted, so the models of earlier cell
#' types have already run: at least \code{min_donors} donors with
#' \code{min_cells} cells and
#' complete exposure and covariate values, \code{min_group_donors} donors in
#' each group of a binary exposure, an exposure that varies among the
#' donors, and at least one gene that passes the expression filter. Every
#' backend makes these checks in the same way. A covariate column that is
#' collinear with the exposure and the other covariates in a cell type is
#' dropped from that cell type's design, with a warning, and the test is not
#' adjusted for it. The edgeR backend also requires more than two residual
#' degrees of freedom; the DESeq2 and voom-dream backends do not make this
#' check, and for them a design with as many donors as coefficients is an
#' error of the backend.
#'
#' An error of the backend while it fits a cell type is not such a
#' requirement, and by default it stops the call, as a failed exposure stops
#' \code{\link{run_multi_exwas}}: without the cell type, \code{padj_global}
#' would adjust over a smaller family than the one the call asked for. With
#' \code{on_error = "skip"} the cell type is left out with a warning,
#' \code{padj_global} covers the fitted cell types only, and
#' \code{metadata(result)$failed_celltypes} lists the cell types left out
#' with the backend's messages.
#'
#' \strong{What the p-values and their adjustments assume.} The p-values are
#' those of the backend's model of the donor pseudobulk counts, with its
#' empirical-Bayes moderation. They rest on that model's distributional
#' assumptions, most of all when donors are few and for the smallest
#' p-values, which are the ones an adjustment over many thousands of tests
#' reads. \code{padj} and \code{padj_global} are Benjamini-Hochberg
#' adjustments of these p-values. Each is guaranteed to keep the expected
#' share of false calls in its family at or below the threshold when the
#' p-values of the tests without an effect are valid down to the levels that
#' it compares them with, the smallest of which is the threshold divided by
#' the number of tests in the family, and when their dependence is of a kind
#' that the procedure allows; nothing in the result shows that this holds for
#' a given data set.
#' \code{padj} makes each cell type a family of its own, so the lists of
#' several cell types read together are several families. Both adjustments
#' count tests, one for each gene and cell type: a list of the genes called
#' in any cell type is another family, and the share of false genes in it
#' can be larger than the share of false calls. The vignette
#' \code{vignette("permutation-and-power", package = "exposomeSC")} fits an
#' analysis again after permuting the exposure among the donors, within the
#' strata that the model adjusts for.
#'
#' @references
#' Squair JW et al. (2021). Confronting false discoveries in
#' single-cell differential expression. \emph{Nat Commun}
#' 12:5692. \doi{10.1038/s41467-021-25960-2}
#'
#' Chen Y, Chen L, Lun ATL, Baldoni PL, Smyth GK (2025). edgeR v4: powerful
#' differential analysis of sequencing data with expanded functionality and
#' improved support for small counts and larger datasets. \emph{Nucleic Acids
#' Research} 53(2):gkaf018. \doi{10.1093/nar/gkaf018}
#'
#' Hoffman GE, Roussos P (2021). Dream: powerful differential expression
#' analysis for repeated measures designs. \emph{Bioinformatics}
#' 37(2):192--201. \doi{10.1093/bioinformatics/btaa687}
#'
#' Hoffman GE, Schadt EE (2016). variancePartition: interpreting drivers of
#' variation in complex gene expression studies. \emph{BMC Bioinformatics}
#' 17:483. \doi{10.1186/s12859-016-1323-z}
#'
#' @seealso \code{\link{donor_pseudobulk}} for the pseudobulk counts,
#'   \code{\link{run_multi_exwas}} for several exposures.
#' @concept pseudobulk
#' @concept differential expression
#' @concept exposome
#' @concept ExWAS
#' @concept cell type
#' @export
#' @rdname run_sc_exwas
#' @examples
#' library(SingleCellExperiment)
#' library(S4Vectors)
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
#' result <- run_sc_exwas(scee, exposure = "E1",
#'     celltype_col = "cell_type", min_cells = 5L)
#' head(result)
#' metadata(result)$parameters$statistic_type
setMethod("run_sc_exwas",
    "SingleCellExposomeExperiment",
    function(x, exposure, celltype_col = "cell_type", celltypes = NULL,
             covariates = NULL,
             min_cells = 10L,
             min_donors = 5L,
             filter_genes = TRUE,
             method = c("edgeR", "DESeq2", "voom_dream"),
             min_group_donors = 5L,
             filter_min_count = 10L,
             filter_min_total_count = 15L,
             filter_method = c("fixed_support", "filterByExpr"),
             filter_min_cpm = 1,
             filter_min_donors = 5L,
             test_features = NULL,
             robust = TRUE,
             on_error = c("stop", "skip"),
             ...) {

    method <- match.arg(method)
    on_error <- match.arg(on_error)
    .stop_on_unused_dots("run_sc_exwas", ...)
    .check_sc_exwas_arguments(min_cells, min_donors, filter_genes,
                              min_group_donors)
    exposure <- .single_name(exposure, "exposure")

    if (method != "edgeR" && !is.null(test_features)) {
        stop(
            "test_features is currently supported only by method='edgeR'; ",
            "refusing to ignore the requested hypothesis family."
        )
    }

    if (method == "edgeR") {
        filter_method <- match.arg(filter_method)
    }
    switch(method,
        edgeR = .run_sc_exwas_edger(
            x = x,
            exposure = exposure,
            celltype_col = celltype_col,
            celltypes = celltypes,
            covariates = covariates,
            min_cells = min_cells,
            min_donors = min_donors,
            min_group_donors = min_group_donors,
            filter_genes = filter_genes,
            filter_min_count = filter_min_count,
            filter_min_total_count = filter_min_total_count,
            filter_method = filter_method,
            filter_min_cpm = filter_min_cpm,
            filter_min_donors = filter_min_donors,
            test_features = test_features,
            robust = robust,
            on_error = on_error
        ),
        DESeq2 = .run_sc_exwas_deseq2(
            x, exposure, celltype_col, celltypes, covariates,
            min_cells, min_donors, filter_genes, on_error,
            min_group_donors = min_group_donors
        ),
        voom_dream = .run_sc_exwas_voom_dream(
            x, exposure, celltype_col, celltypes, covariates,
            min_cells, min_donors, filter_genes, on_error,
            min_group_donors = min_group_donors
        )
    )
})

# An error of the backend while it fits one cell type. Leaving the cell type
# out would shrink the family that padj_global adjusts over, so the call
# stops, as run_multi_exwas() stops for a failed exposure. With
# on_error = "skip" the cell type is left out with a warning instead, and the
# value, a record of the failure, takes the place of the fit.
.backend_failure <- function(backend, celltype, error, on_error) {
    backend_message <- paste(conditionMessage(error), collapse = "\n")
    failed <- paste0(
        backend, " failed for cell type '", celltype, "': ",
        backend_message, "\n"
    )
    if (!identical(on_error, "skip")) {
        reason <- paste0(
            "The call stops because leaving the cell type out would shrink ",
            "the family that padj_global adjusts over; on_error = \"skip\" ",
            "leaves it out with a warning."
        )
        stop(failed, reason, call. = FALSE)
    }
    outcome <- paste0(
        "The cell type is left out (on_error = \"skip\"): padj_global ",
        "covers the fitted cell types only."
    )
    warning(failed, outcome, call. = FALSE)
    structure(
        list(celltype = celltype, message = backend_message),
        class = "sc_exwas_backend_failure"
    )
}

# Whether a fit is the record that .backend_failure() returns.
.is_backend_failure <- function(value) {
    inherits(value, "sc_exwas_backend_failure")
}

# Add the cell types left out under on_error = "skip" to the metadata of a
# run_sc_exwas() result: the backend's messages, named by cell type. A result
# without a failure is left as it is.
.record_backend_failures <- function(result, failures) {
    if (length(failures)) {
        S4Vectors::metadata(result)$failed_celltypes <- failures
    }
    result
}


# Settings recorded in metadata(result)$parameters by every backend.
.sc_exwas_common_parameters <- function(method, exposure, covariates,
                                         min_cells, min_donors,
                                         filter_genes, se_method,
                                         statistic_type, backend_version) {
    list(
        method = method,
        exposure = exposure,
        covariates = covariates,
        min_cells = as.integer(min_cells),
        min_donors = as.integer(min_donors),
        filter_genes = filter_genes,
        backend_version = backend_version,
        aggregation = "sum of raw counts per donor and cell type",
        schema_version = "exposomeSC_sc_exwas_v3",
        se_method = se_method,
        statistic_type = statistic_type,
        multiplicity = "BH across all tested gene-by-cell-type hypotheses"
    )
}

# Package versions recorded as backend_version: `packages`, the backend's
# own, first, then edgeR and limma. Every backend calls edgeR; limma does
# the empirical Bayes steps of the edgeR and voom-dream backends.
.backend_versions <- function(packages = character()) {
    packages <- unique(c(packages, "edgeR", "limma"))
    vapply(packages, function(package) {
        as.character(utils::packageVersion(package))
    }, character(1))
}

# Expression filter shared by the DESeq2 and voom-dream backends: genes
# detected (count > 0) in at least 20% of donors and in at least two.
.detected_in_donors <- function(pb_mat, filter_genes) {
    if (filter_genes) {
        min_samples <- max(2L, ceiling(0.2 * ncol(pb_mat)))
        rowSums(pb_mat > 0) >= min_samples
    } else {
        rowSums(pb_mat) > 0
    }
}

# The pseudobulk of a cell type's complete donors, restricted to the genes
# that pass .detected_in_donors(). The filter does not use the design, so a
# scan of run_multi_exwas() computes it once for each set of donors.
.detected_counts <- function(scan, stratum, celltype, filter_genes) {
    keep <- .scan_value(
        scan,
        list("detected in donors", celltype, stratum$donors, filter_genes),
        function() .detected_in_donors(stratum$pb_mat, filter_genes)
    )
    stratum$pb_mat[keep, , drop = FALSE]
}

# DESeq2's size factors for a DESeqDataSet, estimated as DESeq() estimates
# them when it finds none.
.deseq2_size_factors <- function(dds) {
    DESeq2::sizeFactors(DESeq2::estimateSizeFactors(dds))
}

# The TMM normalisation factors of the voom-dream backend, from the library
# sizes of the retained genes: the factors that edgeR::normLibSizes() stores
# in a DGEList.
.voom_norm_factors <- function(dge) {
    edgeR::normLibSizes(dge)$samples$norm.factors
}

# Aggregate one cell type and keep donors with a complete design. Returns
# NULL, with the warnings the backends have always given, when the cell type
# has too few donors.
.sc_exwas_celltype_data <- function(inputs, celltype, exposure, covariates,
                                    min_cells, min_donors) {
    aggregated <- .sc_exwas_aggregate(inputs, celltype, min_cells)
    if (is.null(aggregated)) {
        warning("Skipping ", celltype, ": no donors with >= ",
                min_cells, " cells", call. = FALSE)
        return(NULL)
    }
    if (length(aggregated$valid_donors) < min_donors) {
        warning("Skipping ", celltype, ": only ",
                length(aggregated$valid_donors), " donors with >= ",
                min_cells, " cells (need >= ", min_donors, ")",
                call. = FALSE)
        return(NULL)
    }
    design <- .sc_exwas_design_data(
        inputs$exp_data, aggregated$valid_donors, exposure, covariates
    )
    donors <- aggregated$valid_donors[design$complete]
    if (length(donors) < min_donors) {
        warning(
            "Skipping ", celltype, ": only ", length(donors),
            " complete donors with >= ", min_cells, " cells (need >= ",
            min_donors, ").",
            call. = FALSE
        )
        return(NULL)
    }
    list(
        donors = donors,
        pb_mat = aggregated$pb_mat[, design$complete, drop = FALSE],
        n_cells = aggregated$n_cells[design$complete],
        design = design
    )
}

# Per-cell-type diagnostics of the DESeq2 and voom-dream backends. `design`
# is the value of .sc_exwas_design().
.sc_exwas_basic_diagnostics <- function(stratum, n_genes_tested,
                                        filter_genes, design) {
    list(
        n_donors = length(stratum$donors),
        donor_ids = stratum$donors,
        n_genes_input = nrow(stratum$pb_mat),
        n_genes_tested = n_genes_tested,
        filter_method = if (isTRUE(filter_genes)) {
            "detected_in_20pct_of_donors"
        } else {
            "nonzero"
        },
        design_columns = colnames(design$design),
        dropped_design_columns = design$dropped_design,
        min_cells = min(stratum$n_cells),
        median_cells = stats::median(stratum$n_cells)
    )
}


# DESeq2 backend (internal)
.run_sc_exwas_deseq2 <- function(x, exposure, celltype_col, celltypes,
                                 covariates, min_cells, min_donors,
                                 filter_genes, on_error = "stop",
                                 min_group_donors) {
    if (!requireNamespace("DESeq2", quietly = TRUE)) {
        stop("Package 'DESeq2' is required for method = 'DESeq2'. ",
             "Install it with BiocManager::install('DESeq2').")
    }
    inputs <- .sc_exwas_inputs(x, exposure, covariates, celltype_col,
                               celltypes)
    celltypes <- inputs$celltypes
    design_formula <- stats::reformulate(c("exposure", covariates))
    tables <- stats::setNames(vector("list", length(celltypes)), celltypes)
    diagnostics <- list()
    failures <- character()

    for (ct in celltypes) {
        stratum <- .sc_exwas_celltype_data(
            inputs, ct, exposure, covariates, min_cells, min_donors
        )
        if (is.null(stratum)) next
        design <- .sc_exwas_design(
            design_formula, stratum$design, ct, min_group_donors
        )
        if (is.null(design)) next
        if (length(stratum$donors) < 8L) {
            warning("Cell type '", ct, "': only ",
                    length(stratum$donors),
                    " donors -- DESeq2 dispersion estimates ",
                    "may be unreliable. Consider ",
                    "interpreting results cautiously.",
                    call. = FALSE)
        }
        pb_mat <- .detected_counts(inputs$scan, stratum, ct, filter_genes)
        if (nrow(pb_mat) == 0) {
            warning("Skipping ", ct, ": no gene passed expression filtering.",
                    call. = FALSE)
            next
        }

        table_ct <- tryCatch({
            dds <- DESeq2::DESeqDataSetFromMatrix(
                countData = pb_mat,
                colData = stratum$design$data,
                design = .kept_design_formula(design$design))
            ## the size factors that DESeq() would estimate; they depend on
            ## the counts only, so a scan of run_multi_exwas() estimates
            ## them once for each set of donors
            DESeq2::sizeFactors(dds) <- .scan_value(
                inputs$scan,
                list("DESeq2 size factors", ct, stratum$donors, filter_genes),
                function() .deseq2_size_factors(dds)
            )
            dds <- DESeq2::DESeq(dds, quiet = TRUE)
            res <- DESeq2::results(dds, name = "exposure")
            .sc_exwas_result_frame(
                gene = rownames(res),
                celltype = ct,
                log2FC = res$log2FoldChange,
                se = res$lfcSE,
                statistic = res$stat,
                pvalue = res$pvalue,
                logCPM = edgeR::aveLogCPM(pb_mat[rownames(res), ,
                                                 drop = FALSE]),
                exposure = exposure,
                n_donors = length(stratum$donors),
                n_unexposed = stratum$design$n_unexposed,
                n_exposed = stratum$design$n_exposed,
                min_cells = min(stratum$n_cells),
                median_cells = stats::median(stratum$n_cells),
                method = "DESeq2_Wald"
            )
        }, error = function(e) {
            .backend_failure("DESeq2", ct, e, on_error)
        })
        if (.is_backend_failure(table_ct)) {
            failures[[as.character(ct)]] <- table_ct$message
            next
        }
        .warn_dropped_design(ct, design$dropped_design)
        tables[[ct]] <- table_ct
        diagnostics[[ct]] <- .sc_exwas_basic_diagnostics(
            stratum, nrow(table_ct), filter_genes, design
        )
    }

    result <- .sc_exwas_finalise(
        tables, diagnostics,
        c(
            .sc_exwas_common_parameters(
                method = "DESeq2", exposure = exposure,
                covariates = covariates, min_cells = min_cells,
                min_donors = min_donors, filter_genes = filter_genes,
                se_method = "DESeq2_lfcSE",
                statistic_type = "wald_z",
                backend_version = .backend_versions("DESeq2")
            ),
            list(min_group_donors = as.integer(min_group_donors))
        )
    )
    .record_backend_failures(result, failures)
}


# Robust edgeR quasi-likelihood backend (internal)
#
# Library sizes are computed from the complete pseudobulk transcriptome before
# expression filtering. Filtering therefore changes only the tested hypothesis
# universe, never the offset for a retained gene.
#
# Each cell type goes through five steps, one or two functions each:
#   1. pseudobulk  .edger_pseudobulk()
#   2. design      .edger_design()
#   3. fit         .edger_filter(), .edger_fit()
#   4. extraction  .edger_extract(), .edger_table()
#   5. assembly    .edger_diagnostics(); once for the run, .edger_parameters()
# A step that cannot be done for a cell type gives a warning and returns
# NULL, and the cell type is left out. .edger_fit_celltype() runs the first
# three steps. An error of edgeR in the fit step is not such a case: it stops
# the call, or with on_error = "skip" gives a warning and the record of
# .backend_failure() in place of the fit.
.run_sc_exwas_edger <- function(x, exposure, celltype_col, celltypes,
                                covariates, min_cells,
                                min_donors, min_group_donors,
                                filter_genes, filter_min_count,
                                filter_min_total_count, filter_method,
                                filter_min_cpm, filter_min_donors,
                                test_features, robust, on_error = "stop") {
    .check_edger_arguments(
        filter_min_cpm = filter_min_cpm,
        filter_min_donors = filter_min_donors,
        filter_min_count = filter_min_count,
        filter_min_total_count = filter_min_total_count, robust = robust
    )
    filter_method <- match.arg(
        filter_method,
        choices = c("fixed_support", "filterByExpr")
    )
    inputs <- .sc_exwas_inputs(x, exposure, covariates, celltype_col,
                               celltypes)
    .check_test_features(test_features, rownames(inputs$counts))
    celltypes <- inputs$celltypes

    design_formula <- stats::reformulate(c("exposure", covariates))
    tables <- stats::setNames(vector("list", length(celltypes)), celltypes)
    diagnostics <- list()
    failures <- character()
    filter <- list(
        genes = filter_genes, method = filter_method,
        min_cpm = filter_min_cpm, min_donors = filter_min_donors,
        min_count = filter_min_count,
        min_total_count = filter_min_total_count
    )

    for (celltype in celltypes) {
        fitted <- .edger_fit_celltype(
            inputs, celltype, exposure, covariates, design_formula,
            min_cells, min_donors, min_group_donors, filter, robust,
            on_error
        )
        if (is.null(fitted)) {
            next
        }
        if (.is_backend_failure(fitted)) {
            failures[[as.character(celltype)]] <- fitted$message
            next
        }
        if (!is.null(test_features)) {
            filtered_requested <- setdiff(
                test_features,
                rownames(fitted$table)
            )
            if (length(filtered_requested)) {
                stop(
                    "Requested test_features did not pass expression ",
                    "filtering in cell type '", celltype, "': ",
                    paste(filtered_requested, collapse = ", "),
                    ". Adjust the pre-specified support rule explicitly ",
                    "or report the target as not estimable."
                )
            }
        }
        result <- .edger_extract(fitted$table, test_features)
        tables[[celltype]] <- .edger_table(
            result, fitted, celltype, exposure, robust
        )
        diagnostics[[celltype]] <- .edger_diagnostics(
            fitted, result, test_features, filter
        )
    }

    parameters <- .edger_parameters(
        exposure, covariates, min_cells, min_donors, min_group_donors,
        filter, test_features, robust
    )
    result <- .sc_exwas_finalise(tables, diagnostics, parameters)
    .record_backend_failures(result, failures)
}

# Steps 1 to 3 for one cell type. Returns the results of the three steps in
# one list, NULL when a step has left the cell type out, or the record of
# .backend_failure() when edgeR failed and on_error = "skip".
.edger_fit_celltype <- function(inputs, celltype, exposure, covariates,
    design_formula, min_cells, min_donors, min_group_donors, filter,
    robust, on_error = "stop") {
    stratum <- .edger_pseudobulk(
        inputs, celltype, exposure, covariates, min_cells, min_donors
    )
    if (is.null(stratum)) {
        return(NULL)
    }
    design <- .edger_design(
        design_formula, stratum$design_info, celltype, min_group_donors
    )
    if (is.null(design)) {
        return(NULL)
    }
    fit <- .edger_fit(
        stratum$pseudobulk, design, filter, robust, celltype, on_error,
        scan = inputs$scan
    )
    if (is.null(fit) || .is_backend_failure(fit)) {
        return(fit)
    }
    c(stratum, design, fit)
}

# Step 1, pseudobulk: the counts of a cell type summed by donor, for the
# donors with enough cells and complete exposure and covariate values.
.edger_pseudobulk <- function(inputs, celltype, exposure, covariates,
    min_cells, min_donors) {
    aggregated <- .sc_exwas_aggregate(inputs, celltype, as.integer(min_cells))
    if (is.null(aggregated)) {
        warning(
            "Skipping ", celltype, ": no donors with >= ",
            min_cells, " cells.",
            call. = FALSE
        )
        return(NULL)
    }

    design_info <- .sc_exwas_design_data(
        inputs$exp_data, aggregated$valid_donors, exposure, covariates
    )
    donors <- aggregated$valid_donors[design_info$complete]
    pseudobulk <- aggregated$pb_mat[, design_info$complete, drop = FALSE]
    donor_cells <- aggregated$n_cells[design_info$complete]

    if (length(donors) < min_donors) {
        warning(
            "Skipping ", celltype, ": only ", length(donors),
            " complete donors with >= ", min_cells, " cells.",
            call. = FALSE
        )
        return(NULL)
    }
    list(
        donors = donors, design_info = design_info,
        pseudobulk = pseudobulk, donor_cells = donor_cells
    )
}

# Step 2, design: the checks of .sc_exwas_design(), which every backend
# makes, and the edgeR backend's own requirement of more than two residual
# degrees of freedom.
.edger_design <- function(design_formula, design_info, celltype,
    min_group_donors) {
    design <- .sc_exwas_design(
        design_formula, design_info, celltype, min_group_donors
    )
    if (is.null(design)) {
        return(NULL)
    }
    if (nrow(design$design) <= ncol(design$design) + 2L) {
        warning(
            "Skipping ", celltype,
            ": insufficient residual degrees of freedom.",
            call. = FALSE
        )
        return(NULL)
    }
    design
}

# The design checks made for a cell type before any backend fits its model:
# each group of a binary exposure needs min_group_donors complete donors, the
# exposure must be identifiable, and covariate columns that are collinear
# with the other terms are dropped. Returns the model matrix of the complete
# donors and the names of the dropped columns, or NULL, with a warning, when
# the cell type is skipped.
.sc_exwas_design <- function(design_formula, design_info, celltype,
    min_group_donors) {
    group_counts <- design_info$group_counts
    if (length(group_counts) && any(group_counts < min_group_donors)) {
        warning(
            "Skipping ", celltype,
            ": binary exposure group has fewer than ",
            min_group_donors, " complete donors.",
            call. = FALSE
        )
        return(NULL)
    }

    design_full <- stats::model.matrix(
        design_formula,
        data = design_info$data
    )
    design <- .identifiable_design(design_full)
    if (is.null(design)) {
        warning(
            "Skipping ", celltype,
            ": the exposure is not identifiable.",
            call. = FALSE
        )
        return(NULL)
    }
    dropped_design <- setdiff(colnames(design_full), colnames(design))
    list(design = design, dropped_design = dropped_design)
}

# The model formula of the columns that .sc_exwas_design() kept, for the
# backends that take a formula. Without a dropped column it is the formula
# of the call.
.kept_design_formula <- function(design) {
    stats::reformulate(setdiff(colnames(design), "(Intercept)"))
}

# A covariate column dropped by .sc_exwas_design() matters only for a cell
# type that is fitted, so each backend reports it after the fit.
.warn_dropped_design <- function(celltype, dropped_design) {
    if (length(dropped_design)) {
        warning(
            celltype, ": covariate column(s) ",
            paste(dropped_design, collapse = ", "),
            " dropped from the design as collinear with the other ",
            "terms; the test is not adjusted for them.",
            call. = FALSE
        )
    }
    invisible(NULL)
}

# Step 3, fit, first part: library sizes from the complete transcriptome,
# then the expression filter and TMM normalisation. Unless filterByExpr() is
# asked for, the filter does not use the design, and a scan of
# run_multi_exwas() computes the filter and the library sizes once for each
# cell type and set of donors.
.edger_filter <- function(pseudobulk, design, filter, celltype,
    scan = NULL) {
    if (isTRUE(filter$genes) && identical(filter$method, "filterByExpr")) {
        scan <- NULL
    }
    filtered <- .scan_value(
        scan, list("edgeR filter", celltype, colnames(pseudobulk), filter),
        function() .edger_filter_values(pseudobulk, design, filter)
    )
    if (!any(filtered$keep)) {
        warning(
            "Skipping ", celltype, ": no gene passed expression filtering.",
            call. = FALSE
        )
        return(NULL)
    }
    dge <- edgeR::DGEList(
        counts = pseudobulk,
        lib.size = pmax(filtered$full_library_size, 1)
    )
    dge <- dge[filtered$keep, , keep.lib.sizes = TRUE]
    ## the factors that edgeR::normLibSizes(dge, method = "TMM") stores
    dge$samples$norm.factors <- filtered$norm_factors
    list(dge = dge, full_library_size = filtered$full_library_size)
}

# The values of .edger_filter() that a scan keeps: the complete-transcriptome
# library sizes, the genes that pass the filter and the TMM normalisation
# factors of those genes.
.edger_filter_values <- function(pseudobulk, design, filter) {
    full_library_size <- colSums(pseudobulk)
    dge <- edgeR::DGEList(
        counts = pseudobulk,
        lib.size = pmax(full_library_size, 1)
    )
    keep <- .edger_keep(
        dge, pseudobulk, design, filter$genes, filter$method,
        filter$min_cpm, filter$min_donors, filter$min_count,
        filter$min_total_count
    )
    norm_factors <- if (any(keep)) {
        dge <- dge[keep, , keep.lib.sizes = TRUE]
        edgeR::normLibSizes(dge, method = "TMM")$samples$norm.factors
    }
    list(
        keep = keep, full_library_size = full_library_size,
        norm_factors = norm_factors
    )
}

# Step 3, fit, second part: the quasi-likelihood fit and the test of the
# exposure coefficient. `design` is the value of .edger_design(). An error
# of edgeR stops the call unless on_error = "skip".
.edger_fit <- function(pseudobulk, design, filter, robust, celltype,
    on_error = "stop", scan = NULL) {
    filtered <- .edger_filter(
        pseudobulk, design$design, filter, celltype, scan
    )
    if (is.null(filtered)) {
        return(NULL)
    }
    fit_result <- tryCatch({
        ## edgeR v4 quasi-likelihood: the NB dispersion is set inside
        ## glmQLFit(), so no estimateDisp() step is needed.
        fit <- edgeR::glmQLFit(
            filtered$dge,
            design$design,
            robust = robust,
            legacy = FALSE
        )
        test <- edgeR::glmQLFTest(fit, coef = "exposure")
        list(
            fit = fit,
            table = edgeR::topTags(
                test,
                n = Inf,
                sort.by = "none"
            )$table
        )
    }, error = function(e) {
        .backend_failure("edgeR", celltype, e, on_error)
    })
    if (.is_backend_failure(fit_result)) {
        return(fit_result)
    }
    ## a dropped covariate matters only for a cell type that is fitted
    .warn_dropped_design(celltype, design$dropped_design)
    c(fit_result, list(
        full_library_size = filtered$full_library_size,
        normalisation_factors = filtered$dge$samples$norm.factors
    ))
}

# Step 4, extraction: the rows of the fitted genes that are tested.
.edger_extract <- function(fitted_result, test_features) {
    tested <- if (is.null(test_features)) {
        rep(TRUE, nrow(fitted_result))
    } else {
        rownames(fitted_result) %in% test_features
    }
    fitted_result[tested, , drop = FALSE]
}

# Step 4, extraction: the result table of a cell type.
# glmQLFTest reports a quasi-likelihood F statistic, not a Wald statistic, and
# does not provide a coefficient standard error. Retain a signed square root
# only as a directional ranking statistic; it must never be inverted to
# manufacture an SE or confidence interval.
.edger_table <- function(result, fitted, celltype, exposure, robust) {
    .sc_exwas_result_frame(
        gene = rownames(result),
        celltype = celltype,
        log2FC = result$logFC,
        se = rep(NA_real_, nrow(result)),
        statistic = sign(result$logFC) * sqrt(pmax(result$F, 0)),
        pvalue = result$PValue,
        logCPM = result$logCPM,
        exposure = exposure,
        n_donors = length(fitted$donors),
        n_unexposed = fitted$design_info$n_unexposed,
        n_exposed = fitted$design_info$n_exposed,
        min_cells = min(fitted$donor_cells),
        median_cells = stats::median(fitted$donor_cells),
        method = if (isTRUE(robust)) "edgeR_robust_QL" else "edgeR_QL"
    )
}

# Step 5, assembly: the diagnostics of a fitted cell type, as they are kept
# in metadata(result)$diagnostics.
.edger_diagnostics <- function(fitted, result, test_features, filter) {
    list(
        n_donors = length(fitted$donors),
        donor_ids = fitted$donors,
        n_genes_input = nrow(fitted$pseudobulk),
        n_genes_fit = nrow(fitted$table),
        n_genes_tested = nrow(result),
        test_feature_ids = rownames(result),
        n_test_features_requested = if (is.null(test_features)) {
            nrow(fitted$table)
        } else {
            length(test_features)
        },
        filter_method = if (isTRUE(filter$genes)) {
            filter$method
        } else {
            "nonzero"
        },
        filter_min_cpm = filter$min_cpm,
        filter_min_donors = as.integer(filter$min_donors),
        filter_min_count = filter$min_count,
        filter_min_total_count = filter$min_total_count,
        full_library_size = fitted$full_library_size,
        normalisation_factors = fitted$normalisation_factors,
        design_columns = colnames(fitted$design),
        dropped_design_columns = fitted$dropped_design,
        design_rank = qr(fitted$design)$rank,
        residual_df = min(
            if (!is.null(fitted$fit$df.residual.adj)) {
                fitted$fit$df.residual.adj
            } else if (!is.null(fitted$fit$df.residual.zeros)) {
                fitted$fit$df.residual.zeros
            } else {
                fitted$fit$df.residual
            },
            na.rm = TRUE
        ),
        min_cells = min(fitted$donor_cells),
        median_cells = stats::median(fitted$donor_cells)
    )
}

# Step 5, assembly: the settings of the run, as they are kept in
# metadata(result)$parameters.
.edger_parameters <- function(exposure, covariates, min_cells, min_donors,
    min_group_donors, filter, test_features, robust) {
    c(
        .sc_exwas_common_parameters(
            method = "edgeR", exposure = exposure, covariates = covariates,
            min_cells = min_cells, min_donors = min_donors,
            filter_genes = filter$genes,
            se_method = "not_available_edgeR_QL",
            statistic_type = "signed_sqrt_qlf",
            backend_version = .backend_versions()
        ),
        list(
            min_group_donors = as.integer(min_group_donors),
            filter_method = filter$method,
            filter_min_cpm = filter$min_cpm,
            filter_min_donors = as.integer(filter$min_donors),
            filter_min_count = filter$min_count,
            filter_min_total_count = filter$min_total_count,
            test_features = test_features,
            n_test_features_requested = if (is.null(test_features)) {
                NULL
            } else {
                length(test_features)
            },
            robust = robust,
            edger_version = as.character(utils::packageVersion("edgeR")),
            ql_legacy = FALSE
        )
    )
}

# Argument checks shared by every backend. The counts must be whole numbers,
# so that the threshold applied is the one recorded in the parameters.
.check_sc_exwas_arguments <- function(min_cells, min_donors, filter_genes,
                                      min_group_donors) {
    if (!.is_whole_number(min_cells) || min_cells < 1) {
        stop("min_cells must be one positive integer.")
    }
    if (!.is_whole_number(min_donors) || min_donors < 3) {
        stop("min_donors must be one integer >= 3.")
    }
    if (!is.logical(filter_genes) || length(filter_genes) != 1L ||
            is.na(filter_genes)) {
        stop("filter_genes must be TRUE or FALSE.")
    }
    if (!.is_whole_number(min_group_donors) || min_group_donors < 2) {
        stop("min_group_donors must be one integer >= 2.")
    }
    invisible(NULL)
}

# Whole numbers within the integer range, so that as.integer() keeps them
.is_whole_number <- function(value) {
    is.numeric(value) && length(value) == 1L && is.finite(value) &&
        value == round(value) && abs(value) <= .Machine$integer.max
}

# Argument checks of the edgeR backend.
.check_edger_arguments <- function(filter_min_cpm,
                                   filter_min_donors, filter_min_count,
                                   filter_min_total_count, robust) {
    if (!is.numeric(filter_min_cpm) || length(filter_min_cpm) != 1L ||
            !is.finite(filter_min_cpm) || filter_min_cpm <= 0) {
        stop("filter_min_cpm must be one finite number > 0.")
    }
    if (!is.numeric(filter_min_donors) ||
            length(filter_min_donors) != 1L ||
            !is.finite(filter_min_donors) || filter_min_donors < 1 ||
            filter_min_donors != as.integer(filter_min_donors)) {
        stop("filter_min_donors must be one positive integer.")
    }
    if (!is.numeric(filter_min_count) || length(filter_min_count) != 1L ||
            !is.finite(filter_min_count) || filter_min_count < 0) {
        stop("filter_min_count must be one finite non-negative number.")
    }
    if (!is.numeric(filter_min_total_count) ||
            length(filter_min_total_count) != 1L ||
            !is.finite(filter_min_total_count) ||
            filter_min_total_count < 0) {
        stop(
            "filter_min_total_count must be one finite non-negative number."
        )
    }
    if (!is.logical(robust) || length(robust) != 1L || is.na(robust)) {
        stop("robust must be TRUE or FALSE.")
    }
    invisible(NULL)
}

# test_features must name unique rows of x.
.check_test_features <- function(test_features, feature_ids) {
    if (is.null(test_features)) return(invisible(NULL))
    if (!is.character(test_features) || !length(test_features) ||
            anyNA(test_features) || any(!nzchar(test_features)) ||
            anyDuplicated(test_features)) {
        stop(
            "test_features must be NULL or a non-empty character vector ",
            "of unique, non-missing feature identifiers."
        )
    }
    if (is.null(feature_ids) || anyDuplicated(feature_ids)) {
        stop(
            "Unique feature row names are required when test_features ",
            "is supplied."
        )
    }
    missing_features <- setdiff(test_features, feature_ids)
    if (length(missing_features)) {
        stop(
            "test_features not found in rownames(x): ",
            paste(missing_features, collapse = ", ")
        )
    }
    invisible(NULL)
}

# Keep the intercept and exposure columns and add each nuisance column only
# when it raises the rank. Returns NULL when the exposure is not
# identifiable.
.identifiable_design <- function(design_full) {
    protected <- match(c("(Intercept)", "exposure"), colnames(design_full))
    if (anyNA(protected) ||
            qr(design_full[, protected, drop = FALSE])$rank < 2L) {
        return(NULL)
    }
    keep_design <- protected
    nuisance <- setdiff(seq_len(ncol(design_full)), protected)
    for (column in nuisance) {
        candidate <- cbind(
            design_full[, keep_design, drop = FALSE],
            design_full[, column, drop = FALSE]
        )
        if (qr(candidate)$rank > length(keep_design)) {
            keep_design <- c(keep_design, column)
        }
    }
    design_full[, keep_design, drop = FALSE]
}

# Expression filter of the edgeR backend.
.edger_keep <- function(dge, pseudobulk, design, filter_genes, filter_method,
                        filter_min_cpm, filter_min_donors, filter_min_count,
                        filter_min_total_count) {
    if (!isTRUE(filter_genes)) {
        return(rowSums(pseudobulk) > 0)
    }
    if (identical(filter_method, "fixed_support")) {
        donor_cpm <- edgeR::cpm(
            dge,
            normalized.lib.sizes = FALSE,
            log = FALSE
        )
        return(rowSums(donor_cpm >= filter_min_cpm) >=
            as.integer(filter_min_donors) &
            rowSums(pseudobulk) >= filter_min_total_count)
    }
    edgeR::filterByExpr(
        dge,
        design = design,
        min.count = filter_min_count,
        min.total.count = filter_min_total_count
    )
}


# -------------------------------------------------------
# voom-dream backend (internal)
# Uses the variancePartition voom-dream functions:
#   1. Pseudobulk aggregation per donor x celltype
#   2. voomWithDreamWeights: precision weights from the mean-variance trend
#   3. dream(): ~ exposure + covariates. With one observation per donor there
#      are no random effects, so dream() delegates to limma and the moderated
#      t statistic uses the residual degrees of freedom.
# -------------------------------------------------------
.run_sc_exwas_voom_dream <- function(x, exposure, celltype_col,
    celltypes, covariates, min_cells, min_donors, filter_genes,
    on_error = "stop", min_group_donors) {

    if (!requireNamespace("variancePartition", quietly = TRUE)) {
        stop("Package 'variancePartition' is required for ",
             "method = 'voom_dream'. Install it with ",
             "BiocManager::install('variancePartition').")
    }
    inputs <- .sc_exwas_inputs(x, exposure, covariates, celltype_col,
                               celltypes)
    celltypes <- inputs$celltypes
    form <- stats::reformulate(c("exposure", covariates))
    tables <- stats::setNames(vector("list", length(celltypes)), celltypes)
    diagnostics <- list()
    failures <- character()

    for (ct in celltypes) {
        stratum <- .sc_exwas_celltype_data(
            inputs, ct, exposure, covariates, min_cells, min_donors
        )
        if (is.null(stratum)) next
        design <- .sc_exwas_design(form, stratum$design, ct, min_group_donors)
        if (is.null(design)) next
        form_ct <- .kept_design_formula(design$design)
        meta_df <- stratum$design$data
        ## the filter of the DESeq2 backend: with filter_genes = FALSE only
        ## the genes without any count are left out
        pb_mat <- .detected_counts(inputs$scan, stratum, ct, filter_genes)
        if (nrow(pb_mat) == 0) {
            warning("Skipping ", ct, ": no gene passed expression filtering.",
                    call. = FALSE)
            next
        }

        table_ct <- tryCatch({
            dge <- edgeR::DGEList(counts = pb_mat)
            ## TMM factors of the retained genes; a scan of
            ## run_multi_exwas() computes them once for each set of donors
            dge$samples$norm.factors <- .scan_value(
                inputs$scan,
                list("voom normalisation", ct, stratum$donors, filter_genes),
                function() .voom_norm_factors(dge)
            )
            ## voomWithDreamWeights: precision weights from the
            ## mean-variance trend
            vobj <- variancePartition::voomWithDreamWeights(
                dge, form_ct, meta_df, plot = FALSE)
            ## dream(): no random effects in a one-row-per-donor design,
            ## so this is a weighted limma fit
            fit <- limma::eBayes(
                variancePartition::dream(vobj, form_ct, meta_df))
            tt <- limma::topTable(
                fit, coef = "exposure",
                number = Inf, sort.by = "none")
            .sc_exwas_result_frame(
                gene = rownames(tt),
                celltype = ct,
                log2FC = tt$logFC,
                se = ifelse(tt$t != 0, abs(tt$logFC / tt$t), NA_real_),
                statistic = tt$t,
                pvalue = tt$P.Value,
                logCPM = rowMeans(vobj$E[rownames(tt), , drop = FALSE]),
                exposure = exposure,
                n_donors = length(stratum$donors),
                n_unexposed = stratum$design$n_unexposed,
                n_exposed = stratum$design$n_exposed,
                min_cells = min(stratum$n_cells),
                median_cells = stats::median(stratum$n_cells),
                method = "voom_dream"
            )
        }, error = function(e) {
            .backend_failure("voom-dream", ct, e, on_error)
        })
        if (.is_backend_failure(table_ct)) {
            failures[[as.character(ct)]] <- table_ct$message
            next
        }
        .warn_dropped_design(ct, design$dropped_design)
        tables[[ct]] <- table_ct
        diagnostics[[ct]] <- .sc_exwas_basic_diagnostics(
            stratum, nrow(table_ct), filter_genes, design
        )
    }

    result <- .sc_exwas_finalise(
        tables, diagnostics,
        c(
            .sc_exwas_common_parameters(
                method = "voom_dream", exposure = exposure,
                covariates = covariates, min_cells = min_cells,
                min_donors = min_donors, filter_genes = filter_genes,
                se_method = "limma_moderated_from_t",
                statistic_type = "moderated_t",
                backend_version = .backend_versions("variancePartition")
            ),
            list(min_group_donors = as.integer(min_group_donors))
        )
    )
    .record_backend_failures(result, failures)
}
