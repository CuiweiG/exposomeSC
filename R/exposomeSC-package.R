#' exposomeSC: Cell-Type-Resolved Exposome-Wide Association Studies for
#' Single-Cell RNA-seq
#'
#' Tests donor-level exposures for association with gene expression
#' within cell types, one exposure at a time, with the donor as the unit of
#' inference: pseudobulk differential expression of a donor-level exposure,
#' per cell type, in multi-donor single-cell RNA-seq. Results are
#' associations; the package does not identify causal effects.
#'
#' @section Core analysis:
#' \describe{
#'   \item{\code{\link{build_scee}}}{Build a
#'     SingleCellExposomeExperiment from SCE + exposure matrix}
#'   \item{\code{\link{run_sc_exwas}}}{Pseudobulk test of one exposure in
#'     each cell type (edgeR backend; DESeq2, or limma-voom with fixed
#'     effects only, instead)}
#'   \item{\code{\link{run_sc_exwas_pb_offset}}}{Negative binomial model
#'     of the pseudobulk counts with a donor offset}
#'   \item{\code{\link{run_sc_exwas_glmm}}}{Mixed model of the cells with
#'     donor random effects, linear by default}
#'   \item{\code{\link{run_multi_exwas}}}{Several exposures tested in
#'     turn, with one adjustment across all of them}
#'   \item{\code{\link{donor_pseudobulk}}}{Donor pseudobulk counts per
#'     cell type as SummarizedExperiment objects}
#' }
#'
#' @section Dose-response and mixtures:
#' \describe{
#'   \item{\code{\link{run_dose_response}}}{Polynomial fits of
#'     expression on one exposure, optionally with covariates, and an
#'     F-test of departure from linearity}
#'   \item{\code{\link{run_dose_response_gam}}}{Smooth (GAM) fits of
#'     expression on one exposure via mgcv, optionally with covariates}
#'   \item{\code{\link{run_sc_mixture}}}{Quantile-scored
#'     mixture screening}
#'   \item{\code{\link{run_mixture_qgcomp}}}{Quantile g-computation
#'     with qgcomp}
#'   \item{\code{\link{run_interaction_test}}}{Exposure x
#'     celltype interaction F-test}
#' }
#'
#' @section Cell-level coupling:
#' \describe{
#'   \item{\code{\link{run_cell_coupling}}}{Gene-protein
#'     coupling via meta-regression with confounders}
#' }
#'
#' @section Enrichment and meta-analysis:
#' \describe{
#'   \item{\code{\link{run_gsea}}}{Pathway enrichment via
#'     fgsea}
#'   \item{\code{\link{run_meta_exwas}}}{Cross-cohort
#'     meta-analysis (fixed/random effects)}
#'   \item{\code{\link{estimate_power}}}{Approximate power for a range of
#'     donor numbers (normal approximation with a known dispersion)}
#' }
#'
#' @section Composition:
#' \describe{
#'   \item{\code{\link{run_exposure_composition}}}{Exposure
#'     association with donor-level cell-type composition}
#' }
#'
#' @section Cross-omic networks (exploratory):
#' \describe{
#'   \item{\code{\link{run_celltype_network}}}{Cell-type-resolved
#'     network of transcripts and donor-level molecular measurements}
#'   \item{\code{\link{run_exposure_network}}}{Network restricted to
#'     exposure-associated features}
#'   \item{\code{\link{run_comparative_network}}}{Descriptive
#'     comparison of networks across cell types}
#'   \item{\code{\link{simulate_crossomic_network}}}{Simulated data
#'     with a known network}
#'   \item{\code{\link{plot_celltype_network}},
#'     \code{\link{plot_network_comparison}},
#'     \code{\link{plot_edge_stability}}}{Plots}
#' }
#'
#' @section Preprocessing:
#' \describe{
#'   \item{\code{\link{exposure_impute_lod}}}{Below-LOD
#'     imputation}
#'   \item{\code{\link{as_scee}}}{Convert from rexposome}
#'   \item{\code{\link{seurat_to_exposure}}}{Extract from
#'     Seurat}
#' }
#'
#' @references
#' Squair JW et al. (2021). Confronting false discoveries in
#' single-cell differential expression. \emph{Nat Commun}
#' 12:5692. \doi{10.1038/s41467-021-25960-2}
#'
#' Aitchison J (1986). \emph{The Statistical Analysis of
#' Compositional Data}. Chapman and Hall.
#'
#' @concept pseudobulk
#' @concept differential expression
#' @concept exposome
#' @concept ExWAS
#' @concept cell type
#' @docType package
#' @name exposomeSC-package
#' @aliases exposomeSC
#' @keywords package
"_PACKAGE"
