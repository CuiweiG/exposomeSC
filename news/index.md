# Changelog

## exposomeSC 0.99.5

### Changes that can alter results

- [`run_sc_exwas()`](../reference/run_sc_exwas.md) stops when the
  backend (edgeR, DESeq2 or voom-dream) fails for a cell type, with an
  error that names the cell type and gives the backend’s message. It
  used to leave the cell type out with a warning and adjust
  `padj_global` over the remaining cell types, a smaller family than the
  call asked for, without a record of this in the result. The new
  argument `on_error = "skip"` leaves such a cell type out with a
  warning that says so and lists it, with the backend’s message, in
  `metadata(result)$failed_celltypes`. This change does not affect a
  call in which the backend fails for no cell type. With the DESeq2 and
  voom-dream backends, the calls that now stop include those with a cell
  type whose design the backend cannot fit, such as one with as many
  donors as coefficients; the edgeR backend skips such a cell type with
  a warning, as before.
- [`run_multi_exwas()`](../reference/run_multi_exwas.md) stops in the
  same case, with an error that names the exposure and the cell type; it
  used to leave the tests of that cell type out of `padj_all` with a
  warning. It passes `on_error` on to
  [`run_sc_exwas()`](../reference/run_sc_exwas.md). With
  `on_error = "skip"` the warning of each failed cell type is given once
  per exposure; `padj_all` then covers the fitted tests only, as
  [`?run_multi_exwas`](../reference/run_multi_exwas.md) states.
- The DESeq2 and voom-dream backends of
  [`run_sc_exwas()`](../reference/run_sc_exwas.md) now make the
  group-size, identifiability and collinearity checks of the edgeR
  backend, through one helper that all three use: a cell type with fewer
  than `min_group_donors` complete donors in a group of a binary
  exposure, or whose exposure does not vary among its donors, is skipped
  with a warning, and a covariate column that is collinear with the
  exposure and the other covariates is dropped from that cell type’s
  design with a warning. These backends used to fit a cell type with
  small groups, and failed on a constant exposure or a collinear
  covariate, which left the cell type out with a warning (and, with the
  first change above, would stop the call). `min_group_donors` applies
  to every backend and is recorded in `metadata(result)$parameters`, and
  the diagnostics of every backend have `dropped_design_columns`. Only
  the edgeR backend requires more than two residual degrees of freedom,
  as [`?run_sc_exwas`](../reference/run_sc_exwas.md) states.
- [`run_dose_response()`](../reference/run_dose_response.md) and
  [`run_dose_response_gam()`](../reference/run_dose_response_gam.md)
  stop when the exposure does not vary among the donors in the fit, or
  varies too little relative to its size to be told apart from a
  constant, with or without `covariates`;
  [`run_sc_exwas()`](../reference/run_sc_exwas.md) skips such a cell
  type with a warning instead. Without `covariates`, which the previous
  version did not have,
  [`run_dose_response()`](../reference/run_dose_response.md) used to
  return a row for each gene with `linear_coef` missing. Its
  `p_nonlinear` was missing as well, unless a power of the exposure was
  kept in place of the exposure itself: it then tested a linear trend,
  and `best_model` could be `"quadratic"` or `"cubic"`.
  [`run_dose_response_gam()`](../reference/run_dose_response_gam.md)
  used to fit an exposure that varies too little, leaving it out of the
  linear model, so that `R2_linear` was 0, and giving a `p_nonlinear`
  that changed with the size of the values, at times with warnings from
  mgcv; it refuses an exposure with fewer than four distinct values, as
  before.
- [`run_dose_response()`](../reference/run_dose_response.md) fits the
  quadratic and cubic models to powers of the exposure less its mean
  instead of raw powers. The models are the same, but for an exposure
  that varies little around a large value the raw powers were so nearly
  collinear that [`lm()`](https://rdrr.io/r/stats/lm.html) dropped some
  of them without a message. For an exposure with a standard deviation
  of about 1, adding 1000 to it made
  [`lm()`](https://rdrr.io/r/stats/lm.html) drop the cubic term, so that
  `p_nonlinear` tested the quadratic and `best_model` changed for some
  genes; adding 10,000 made it drop the quadratic term as well, so that
  `p_nonlinear` was missing and `best_model` was `"linear"` for every
  gene. Results for such an exposure now match, to rounding, those for
  the exposure less a constant; for other exposures they change only by
  rounding.

### Changes to arguments and outputs

- [`run_dose_response()`](../reference/run_dose_response.md) and
  [`run_dose_response_gam()`](../reference/run_dose_response_gam.md)
  take `covariates`, columns of `exposureData(x)` that enter every model
  as linear terms. The slope, the test of nonlinearity, the AIC and the
  R² then come from the adjusted models; both functions return these
  per-gene summaries of the fits and no fitted values. A covariate
  column that is collinear with the exposure and the other covariates is
  dropped from the models with a warning, as in
  [`run_sc_exwas()`](../reference/run_sc_exwas.md). Donors with a
  missing covariate are left out with a message. Without `covariates`
  the results are unchanged, except as described above.
- The functions that sum the `"counts"` assay warn, once per call, when
  it holds values that are not whole numbers, and give the share of such
  entries; their help pages say that raw counts are expected. These are
  [`run_sc_exwas()`](../reference/run_sc_exwas.md),
  [`run_multi_exwas()`](../reference/run_multi_exwas.md),
  [`donor_pseudobulk()`](../reference/donor_pseudobulk.md),
  [`run_dose_response()`](../reference/run_dose_response.md),
  [`run_dose_response_gam()`](../reference/run_dose_response_gam.md),
  [`run_interaction_test()`](../reference/run_interaction_test.md),
  [`run_sc_mixture()`](../reference/run_sc_mixture.md),
  [`run_mixture_qgcomp()`](../reference/run_mixture_qgcomp.md),
  [`run_sc_exwas_pb_offset()`](../reference/run_sc_exwas_pb_offset.md),
  [`run_sc_exwas_glmm()`](../reference/run_sc_exwas_glmm.md),
  [`run_celltype_network()`](../reference/run_celltype_network.md),
  [`run_exposure_network()`](../reference/run_exposure_network.md) and
  [`run_cell_coupling()`](../reference/run_cell_coupling.md).
  [`run_cell_coupling()`](../reference/run_cell_coupling.md) checks the
  protein counts of its altExp as well, and names the altExp in that
  warning.
- [`run_multi_exwas()`](../reference/run_multi_exwas.md) sums the counts
  of each cell type once in a call, and computes the expression filter
  and the library sizes once for each cell type and set of donors,
  instead of once for each exposure; an exposure that is missing for
  other donors gets its own. Its results are those of separate
  [`run_sc_exwas()`](../reference/run_sc_exwas.md) calls. With
  `filter_method = "filterByExpr"` the edgeR filter uses the design and
  is still computed for each exposure.
- `metadata(result)$parameters$backend_version` of
  [`run_sc_exwas()`](../reference/run_sc_exwas.md) records the versions
  of edgeR and limma for every backend, and that of DESeq2 or
  variancePartition when that backend runs. It used to record one
  version for the edgeR and DESeq2 backends, and two for voom-dream.

### Documentation

- The README describes the package as pseudobulk differential expression
  of a donor-level exposure, one exposure at a time, per cell type, and
  says who it is for, gives the design limits of the code (numeric
  donor-level covariates, one sample per donor, fixed effects only),
  lists other packages for other designs and shows the output of its
  first example.
- [`?run_sc_exwas`](../reference/run_sc_exwas.md) and the README say
  that standard errors, confidence intervals and
  [`run_meta_exwas()`](../reference/run_meta_exwas.md) need the
  voom-dream or DESeq2 backend, and that the voom-dream backend fits
  fixed effects only.
- Wording in the README, the Description and the help pages that
  suggested an exposome-wide scan, a range of 50 to 1000 donors, or the
  same analysis on another engine in the DESeq2 and voom-dream backends
  is corrected. The dose-response functions are described as
  least-squares and GAM fits, with per-gene tests that are not adjusted
  across genes, and [`estimate_power()`](../reference/estimate_power.md)
  as an approximation.
- [`?run_sc_exwas`](../reference/run_sc_exwas.md) said that from edgeR
  4.10.0 the quasi-likelihood fit gives the same result whether or not
  the data hold the estimates of `estimateDisp()`. It now says that a
  fit after `estimateDisp()` differs slightly, through the average
  log-CPM that `estimateDisp()` stores.
- The main help pages have concept entries: pseudobulk, differential
  expression, exposome, ExWAS and cell type.
- The meta-analysis example of the `exposomeSC` vignette lowers
  `min_group_donors`, which the voom-dream backend now checks.
- The vignette on permutations and power said that `padj` and
  `padj_global` control the false discovery rate. It now calls both
  Benjamini-Hochberg adjustments, as
  [`?run_sc_exwas`](../reference/run_sc_exwas.md) already did, and both
  now say what such an adjustment assumes: p-values of the tests without
  an effect that are valid down to the smallest levels the adjustment
  reads, and dependence of a kind the procedure allows. Both also say
  that `padj` makes each cell type a family of its own, and that a list
  of the genes called is a different family from that of the tests.
  [`?run_sc_exwas`](../reference/run_sc_exwas.md) said that aggregation
  avoids inflated Type I error rates; it now says that aggregation
  removes pseudoreplication and that the p-values still rest on the
  model of the backend. It also said without qualification that gene
  filtering does not use the exposure; it now says this of the default
  rules only, and that with `filter_method = "filterByExpr"` the
  exposure enters the filter through the design.
- [`?run_multi_exwas`](../reference/run_multi_exwas.md) and the package
  help page spoke of one FDR, or a global FDR, across exposures. The
  package help page now speaks of one adjustment.
  [`?run_multi_exwas`](../reference/run_multi_exwas.md) names it as the
  Benjamini-Hochberg adjustment `padj_all`, and says that `padj` and
  `padj_global` in the combined table adjust within each exposure, and
  that the tests of different exposures on the same donors are
  dependent. The `exposomeSC` vignette now says the same of
  `padj_global`.
- The vignette on permutations and power says what the share of p-values
  below 0.05 can and cannot show, that each permuted labelling goes
  through the whole of [`run_sc_exwas()`](../reference/run_sc_exwas.md),
  expression filter included, and that the exposure of donors from
  several studies or batches is to be permuted within each.
  [`?run_sc_exwas_pb_offset`](../reference/run_sc_exwas_pb_offset.md)
  and [`?run_sc_exwas_glmm`](../reference/run_sc_exwas_glmm.md) ask for
  the same permutation within studies or batches, and
  [`?run_sc_exwas_glmm`](../reference/run_sc_exwas_glmm.md) gives the
  properties of the offset model as those that Lee and Han (2024) report
  for pseudobulk models with proper offsets, instead of calling it
  calibration-equivalent.
- [`?run_gsea`](../reference/run_gsea.md),
  [`?run_exposure_network`](../reference/run_exposure_network.md),
  [`?run_exposure_composition`](../reference/run_exposure_composition.md)
  and the network tutorial name a Benjamini-Hochberg adjustment, or a
  threshold on it, as such instead of as a false discovery rate;
  [`?run_gsea`](../reference/run_gsea.md) says that its `padj_global` is
  over all cell types and exposures.

## exposomeSC 0.99.4

- The single-cell values of `incov_pbmc_subset` may now be used and
  redistributed under CC BY 4.0, with the permission of the authors who
  deposited E-MTAB-9357, so the whole data set is under that licence.
  [`?incov_pbmc_subset`](../reference/incov_pbmc_subset.md) quotes their
  statement.

## exposomeSC 0.99.3

- Documentation only. NEWS is cut down to the changes that affect users,
  and [`?incov_pbmc_subset`](../reference/incov_pbmc_subset.md) gives
  the sources and dates of the terms that apply to its single-cell data.

## exposomeSC 0.99.2

### Removed from this release

The first release keeps the donor-level association workflow and the
exploratory cross-sectional networks. Functions outside that core, or
whose estimators have not been validated, are removed rather than
shipped with warnings.

- `run_mediation()`, `run_causal_mediation()`,
  `run_network_mediation()`, `mediational_evalue()` and
  `mediational_evalue_ci()`: their identification assumptions and
  resampling properties have not been validated, and the package reports
  associations, not causal effects.
- `compute_iers()`, whose directness component needed a decomposition
  table that no function in the package produces.
- `run_state_coupling()` and `run_spatial_exwas()`, which lie outside
  the core donor-level analysis and have not been validated.
- `run_differential_network()`, which split a continuous exposure at its
  median and ignored covariates.
- `run_temporal_network()`, whose tests checked only its arguments, with
  `plot_temporal_dynamics()` and the `TemporalNetwork` class.
- `method = "fisher_z"` of
  [`run_comparative_network()`](../reference/run_comparative_network.md):
  networks estimated from the same donors are not independent samples,
  and penalised partial correlations do not follow the distribution the
  test assumes. The comparison is now descriptive; the arguments
  `method` and `adjust`, the columns `p_value` and `p_adjusted` and the
  `method` element of
  [`comparisonSummary()`](../reference/network-accessors.md) are gone.
- The unexported developmental function `run_erd_interventional()`.
- The simulated files `demo_sce.rds` and `demo_exposures.csv`, with
  `?demo_data` and `create_demo_data.R`. Two real data sets replace
  them.

### Changes that can alter results

- [`run_sc_exwas()`](../reference/run_sc_exwas.md) with the edgeR
  backend calls `glmQLFit(legacy = FALSE)` without a preceding
  `estimateDisp()`. edgeR 4.x releases before 4.10.0 used those
  estimates in different ways, so a call could give different results
  with different edgeR versions; edgeR 4.10.0, now required, ignores
  them.
- The voom-dream backend with `filter_genes = FALSE` no longer tests
  genes without any count. Through limma’s empirical Bayes prior, such
  genes changed the standard errors and p-values of the other genes in
  their cell type.
- `run_sc_exwas_glmm(family = "nbinom")` gives each cell type its own
  exposure slope also when
  [`make.names()`](https://rdrr.io/r/base/make.names.html) maps several
  labels to one name; such cell types shared one slope. Before fitting,
  both families now leave out unlabelled cells, the cells of donors with
  a missing exposure or covariate, and any cell type left without cells.
  The linear mixed model had reported the next cell type’s estimate
  under the label of the first when the first was left without cells,
  and with a single labelled cell type it had analysed the unlabelled
  cells as cells of that type.
- [`run_multi_exwas()`](../reference/run_multi_exwas.md) with
  `covariates` and the default `exposures` no longer tests the
  covariates as exposures, which changes `padj_all` and, with the edgeR
  backend, the number of rows.
- An `exposure` given as a factor selects the exposure it names, not the
  one at the position of its integer code
  ([`run_exposure_composition()`](../reference/run_exposure_composition.md)
  still refuses a factor).
- [`exposure_impute_lod()`](../reference/exposure_impute_lod.md) treats
  `NA` as missing, not as below the limit of detection (LOD); the new
  argument `censored` marks the censored values, by default those at or
  below the LOD.
- Its method `"kaplan_meier"` is now `"ros"`, the regression on order
  statistics it computed. Where the censored values were coded as `NA`
  and nothing else was missing, `censored = is.na(exposure_matrix)`
  gives the earlier values of `"lod_sqrt2"`, `"lod_2"` and `"ros"`,
  except with `"ros"` when the detected values are all equal.
- `method = "multiple"` now follows Lubin et al. (2004), a censored
  log-normal fit to a bootstrap sample, where 0.99.1 fitted the detected
  values alone. Its imputations differ from the earlier ones and, with
  few detected and many censored values, can lie orders of magnitude
  below the LOD. With fewer than three detected values it uses
  LOD/sqrt(2) and warns, where 0.99.1 drew uniformly between 0 and the
  LOD.
- The dose-response functions leave out donors with a missing exposure
  value before they count donors, and
  [`run_dose_response_gam()`](../reference/run_dose_response_gam.md)
  caps the default `k` at the number of distinct exposure values.
- [`run_sc_mixture()`](../reference/run_sc_mixture.md) gives an exposure
  whose coefficient cannot be estimated the weight `NA`, not 0, and
  gives `NA` weights and effects, not equal weights and zero effects,
  when no coefficient can be estimated.
- `run_mixture_qgcomp(bootstrap = FALSE)` refers the mixture effect to a
  t distribution on the residual degrees of freedom of the fitted model:
  its intervals are wider, and with covariates its p-values are larger.
- [`run_exposure_composition()`](../reference/run_exposure_composition.md)
  draws from the caller’s random-number stream unless `seed` is given
  (the default was 1). Its permutations leave the residual of a donor
  that is alone in its `permutation_strata` stratum in place; such a
  donor often took the residual of a donor in another stratum.
- [`run_cell_coupling()`](../reference/run_cell_coupling.md) leaves out
  donors with a missing moderator value, and gene-protein pairs whose
  exposure is constant among their donors or collinear with the
  moderators.
- The block graphical lasso of the network functions is now
  [`glasso::glasso()`](https://rdrr.io/pkg/glasso/man/glasso.html) on
  the correlation matrix, with separate within- and between-layer
  penalties; it used to threshold a ridge-regularised inverse.
- The network functions stop when `transform = "vst"` cannot be
  computed, instead of using log-CPM values, and
  [`run_exposure_network()`](../reference/run_exposure_network.md) stops
  when coglasso is not installed, instead of using the block graphical
  lasso.
- [`run_exposure_network()`](../reference/run_exposure_network.md) with
  `covariates` selects features by partial rank correlation. Ranking the
  covariate-adjusted values had put tied values, such as the zeros of
  sparse genes, in the order of the covariates, so that such genes took
  on the correlation of the covariates with the exposure.
- Its stability selection, with or without covariates, counts only the
  candidates that vary among the donors with an exposure value, in the
  default `stability_q` and in the reported `pfer_bound`; constant
  candidates had made the default too large and the bound too small.
- Features that are constant across the donors are left out of a
  network, and
  [`run_exposure_network()`](../reference/run_exposure_network.md) with
  `covariates` no longer selects them. The block graphical lasso had
  kept such a feature as a node without edges and coglasso had failed on
  it; after adjustment for `exposure` or `covariates`, one with the same
  non-zero value in every donor could become rounding noise, scaled to
  unit variance, and gain edges.

### Changes to arguments and outputs

- A `SingleCellExposomeExperiment` stores the name of its donor column
  ([`sampleColumn()`](../reference/SCEE-accessors.md)) instead of a
  `sampleMap` slot; objects saved with 0.99.1 must be rebuilt with
  [`build_scee()`](../reference/build_scee.md).
  [`cbind()`](https://rdrr.io/pkg/BiocGenerics/man/cbind.html) and
  [`rbind()`](https://rdrr.io/pkg/BiocGenerics/man/cbind.html) have
  methods, and `exposureData<-` can add, drop or reorder exposures.
- The analysis functions take the object as `x`, no longer take
  `sample_col`, and default `celltype_col` to `"cell_type"`.
- New [`donor_pseudobulk()`](../reference/donor_pseudobulk.md) returns
  the pseudobulk counts that the models use.
- `run_sc_exwas(method = "dreamlet")` is now `"voom_dream"`, which is
  what it ran (it never used the dreamlet package), and the DESeq2 alias
  `"pseudobulk"` is gone. All backends return the same columns, sorted
  by `padj_global`; DESeq2 results report `logCPM` instead of
  `baseMean`.
- The `padj` column of
  [`run_sc_exwas_glmm()`](../reference/run_sc_exwas_glmm.md) and
  [`run_sc_exwas_pb_offset()`](../reference/run_sc_exwas_pb_offset.md),
  their adjustment across all strata, is now `padj_global`, as in
  [`run_sc_exwas()`](../reference/run_sc_exwas.md).
- [`run_sc_exwas_glmm()`](../reference/run_sc_exwas_glmm.md),
  [`run_sc_exwas_pb_offset()`](../reference/run_sc_exwas_pb_offset.md)
  and [`run_cell_coupling()`](../reference/run_cell_coupling.md) return
  a DataFrame instead of a data.frame, and
  [`run_sc_mixture()`](../reference/run_sc_mixture.md) and
  [`run_mixture_qgcomp()`](../reference/run_mixture_qgcomp.md) a
  DataFrame instead of a list, with the mixture weights in
  [`metadata()`](https://rdrr.io/pkg/S4Vectors/man/Annotated-class.html).
- `exposure_impute_lod(method = "multiple")` returns a SimpleList
  instead of a list;
  [`run_meta_exwas()`](../reference/run_meta_exwas.md) no longer returns
  `meta_z`, an alias of `meta_statistic`;
  [`estimate_power()`](../reference/estimate_power.md) returns the
  `exposure_sd` it was given as a column.
- The results of
  [`run_dose_response()`](../reference/run_dose_response.md) and
  [`run_cell_coupling()`](../reference/run_cell_coupling.md) and the
  edge tables of
  [`run_comparative_network()`](../reference/run_comparative_network.md)
  have no row names.
- [`run_gsea()`](../reference/run_gsea.md) ranks by the `rank_by` column
  only.
- `plot_stability_surface()` is now
  [`plot_edge_stability()`](../reference/plot_edge_stability.md), which
  draws a reference line only at a `threshold` it is given, not at 0.6.
- The network functions take `transform` (`"vst"` or `"log_cpm"`) and
  `genes`, the genes to use, so that the networks of two cell types can
  be built on the same genes.
  [`run_exposure_network()`](../reference/run_exposure_network.md) takes
  `lambda_w` and `lambda_b` (defaults 0.3 and 0.5, the values it used
  before), records its penalties, donors and covariates, and records its
  method as `"exposure_restricted"` instead of `"exposure_driven"`.
  Networks wrapped with `precomputed_network` name their omic-layer
  column `omic_layer`, not `omic`.
- The network classes have constructors and accessors, such as
  [`networkAdjacency()`](../reference/network-accessors.md),
  [`networkNodes()`](../reference/network-accessors.md) and
  [`diffEdges()`](../reference/network-accessors.md) (see
  [`?networkPrecision`](../reference/network-accessors.md)).
- Names that a model formula would misread (such as `"PCB-153"` or `.`),
  names that a function uses for variables of its own, an exposure that
  is also a covariate or moderator of its own analysis, and missing or
  infinite metabolite values in the network functions are now errors
  that name the problem. Such input used to give wrong or empty results
  or unrelated errors, mostly without a message.
- Other input that used to be dropped or misread without a message is
  now an error: several labels in `celltype`, whose cells were pooled; a
  variable to adjust for in the network functions, or an exposure of
  [`as_scee()`](../reference/as_scee.md), that is not in the data; and a
  confounder of
  [`run_cell_coupling()`](../reference/run_cell_coupling.md) that is an
  unordered label with more than two values, which was ranked as if
  ordered.
- [`run_multi_exwas()`](../reference/run_multi_exwas.md) stops when
  [`run_sc_exwas()`](../reference/run_sc_exwas.md) fails for one of its
  exposures, instead of leaving that exposure out of the result and of
  `padj_all` with a warning.

### New data and vignettes

- `hlca_airway_subset`: raw counts of 352 airway epithelial cells from
  12 donors of the Human Lung Cell Atlas core, six heavy smokers and six
  never smokers (CC BY 4.0).
- `incov_pbmc_subset`: 1,032 blood mononuclear cells from 43 patients of
  the INCOV cohort (Su et al. 2020), with 192 antibody counts per cell,
  13 plasma compounds of exogenous origin and 182 plasma metabolites.
  The clinical and plasma tables are CC BY 4.0; for the single-cell
  values, from ArrayExpress E-MTAB-9357, the authors state no licence
  and the EMBL-EBI terms of use apply.
- `inst/scripts/` holds the scripts that build both data sets, and the
  HLCA preparation scripts, which now take their paths as arguments.
- Three vignettes, in BiocStyle and on the real data: `exposomeSC`
  (replacing `exposomeSC-quickstart` and `introduction`),
  `network-tutorial` and `permutation-and-power` (replacing
  `simulation-benchmark`).

### Requirements

- R (\>= 4.6.0) and edgeR (\>= 4.10.0). The coglasso estimator needs
  coglasso (\>= 1.1.0), the block graphical lasso needs glasso, and the
  default `transform = "vst"` needs DESeq2.
- BiocGenerics and scrapper (\>= 1.6.0) are new imports. mediation,
  SpatialExperiment, BiocCheck and statmod are no longer suggested.

## exposomeSC 0.99.1

- The slope-heterogeneity test of `run_state_coupling()` returned an
  `NA` p-value on the macOS builds of the Bioconductor staging checks.
  The fit now tries metafor’s optimisers in turn and keeps only a
  converged fit; if the F test is still unusable, a likelihood-ratio
  test is used, and the `method` field of the `slope_heterogeneity`
  attribute names the test.

## exposomeSC 0.99.0

Initial Bioconductor submission.

### Container and association analysis

- `SingleCellExposomeExperiment` extends `SingleCellExperiment` with
  sample-level exposure data, exposure metadata and the cell-to-donor
  mapping; [`build_scee()`](../reference/build_scee.md) builds one and
  [`as_scee()`](../reference/as_scee.md) converts an ExposomeSet.
- The accessors are [`cellSampleMap()`](../reference/SCEE-accessors.md)
  and [`exposureVariables()`](../reference/SCEE-accessors.md), not
  `sampleMap()` and `exposureNames()`, which MultiAssayExperiment and
  rexposome export as S4 generics; whichever package was attached last
  would have masked the other’s.
- [`run_sc_exwas()`](../reference/run_sc_exwas.md) tests exposures
  within cell types on donor pseudobulk counts, by default with robust
  edgeR quasi-likelihood models;
  [`run_multi_exwas()`](../reference/run_multi_exwas.md) runs several
  exposures.
- [`run_sc_exwas_glmm()`](../reference/run_sc_exwas_glmm.md) fits mixed
  models as an experimental sensitivity analysis; its calibration
  depends on the design and must be checked.
- [`run_dose_response()`](../reference/run_dose_response.md),
  [`run_dose_response_gam()`](../reference/run_dose_response_gam.md) and
  [`run_interaction_test()`](../reference/run_interaction_test.md) for
  dose-response curves and exposure-by-cell-type interaction;
  [`run_sc_mixture()`](../reference/run_sc_mixture.md) and
  [`run_mixture_qgcomp()`](../reference/run_mixture_qgcomp.md) for
  mixtures.
- [`run_exposure_composition()`](../reference/run_exposure_composition.md)
  analyses the relative composition of captured cells; it does not
  estimate absolute tissue abundance.
- [`run_meta_exwas()`](../reference/run_meta_exwas.md) for meta-analysis
  across cohorts, `run_spatial_exwas()` for region-resolved ExWAS via
  SpatialExperiment, and the experimental `run_mediation()` and
  `run_causal_mediation()`.
- [`exposure_impute_lod()`](../reference/exposure_impute_lod.md) imputes
  values below the limit of detection,
  [`seurat_to_exposure()`](../reference/seurat_to_exposure.md) extracts
  donor metadata, [`run_gsea()`](../reference/run_gsea.md) tests gene
  sets with fgsea, and
  [`estimate_power()`](../reference/estimate_power.md) computes power.
- edgeR results report the coefficient standard error as `NA`:
  `glmQLFTest()` gives a quasi-likelihood F test but no standard error.
  The signed square root of F is for ranking only.
- [`run_meta_exwas()`](../reference/run_meta_exwas.md) rejects edgeR
  results, since inverse-variance synthesis needs valid standard errors.
- Functions that take a `seed` restore the caller’s random-number
  generator, including its kind, when they return; seeding goes through
  withr.

### EXPERIMENTAL: Cross-omic network estimation

- [`run_celltype_network()`](../reference/run_celltype_network.md)
  estimates cross-omic networks within a cell type. Its edges are
  model-dependent summaries, not validated conditional-independence
  discoveries.
- [`run_exposure_network()`](../reference/run_exposure_network.md)
  restricts the network to features associated with an exposure, by
  stability selection over a marginal Spearman screen or by univariate
  tests; `network_method` chooses the estimator.
- [`run_comparative_network()`](../reference/run_comparative_network.md)
  classifies edges as shared, unique or differential and reports Jaccard
  overlap; its `fisher_z` mode is experimental. `run_temporal_network()`
  records edge presence over time.
- `run_network_mediation()` is experimental. Plots, a simulator
  ([`simulate_crossomic_network()`](../reference/simulate_crossomic_network.md))
  and the classes `CelltypeNetworkResult`, `NetworkComparison` and
  `TemporalNetwork` complete the module.

### Exposure-Response Decomposition (ERD)

- `run_decomposed_exwas()`, `erd_evalue()` and
  `erd_resolution_sensitivity()` are removed. The coefficient contrast
  they were built on does not identify a direct, indirect or
  cell-abundance-mediated effect, and an expression log2 fold change
  does not determine the risk ratio an E-value needs.
- `run_erd_interventional()` is no longer exported. Its outcome is the
  within-cell-type expression rate, so its indirect effect is at most a
  contextual pathway rather than an abundance contribution, and its
  estimator, resampling and identification have not been validated. A
  function in that state should not sit in the public interface. It
  stays in the package, with its tests, for development.
