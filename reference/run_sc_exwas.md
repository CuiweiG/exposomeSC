# Pseudobulk test of one exposure in each cell type

Performs pseudobulk differential expression analysis of one donor-level
exposure, continuous or binary, in each cell type. Aggregates counts
within each donor-celltype stratum to avoid pseudoreplication, then uses
an empirical-Bayes pseudobulk model for inference.
[`run_multi_exwas`](run_multi_exwas.md) tests several exposures in turn.

## Usage

``` r
run_sc_exwas(x, ...)

# S4 method for class 'SingleCellExposomeExperiment'
run_sc_exwas(
  x,
  exposure,
  celltype_col = "cell_type",
  celltypes = NULL,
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
  ...
)
```

## Arguments

- x:

  A
  [`SingleCellExposomeExperiment`](SingleCellExposomeExperiment-class.md).
  Each cell's donor is read from the `colData` column named by
  [`sampleColumn`](SCEE-accessors.md)`(x)`. The `"counts"` assay must
  hold raw counts; a warning gives the share of its entries that are not
  whole numbers.

- ...:

  Must be empty. Any further argument is an error, so that a misspelled
  argument name cannot silently change the analysis.

- exposure:

  Character. Name of the exposure variable (column in `exposureData`).

- celltype_col:

  Character. Column in `colData` containing cell type annotations.
  Default `"cell_type"`.

- celltypes:

  Character vector (optional). Which cell types to test. Default: all.

- covariates:

  Character vector (optional). Additional covariates from
  `exposureData`. A covariate cannot be called `"exposure"`, the name of
  the model's exposure term, or be the exposure itself, and each name
  must be a syntactic R name (see
  [`make.names`](https://rdrr.io/r/base/make.names.html)) because it
  goes into the model formula; `.`, `...` and names such as `..1`, which
  R reads specially there, cannot be used.

- min_cells:

  Integer. Minimum cells per donor-celltype stratum. Default 10.

- min_donors:

  Integer. Minimum donors per cell type. Default 5, and at least 3, for
  every backend. Cell types with fewer valid donors are skipped with a
  warning.

- filter_genes:

  Logical. If `TRUE` (default), filter low-expression genes before model
  fitting. The edgeR backend defaults to exposure-label-independent
  donor-support filtering; the DESeq2 and voom-dream backends retain
  genes detected in at least 20% of donors. If `FALSE`, every backend
  leaves out, in each cell type, only the genes without any count in the
  donors analysed for it.

- method:

  Character. Backend for differential expression. `"edgeR"` (default)
  uses the edgeR v4 quasi-likelihood pipeline (see Details). `"DESeq2"`
  uses DESeq2 on aggregated counts. `"voom_dream"` uses
  variancePartition's `voomWithDreamWeights()` and `dream()` with
  precision weights from the mean-variance trend (Hoffman and Roussos
  2021). It fits fixed effects only: pseudobulk data have one
  observation per donor and the model has no random effects, so
  `dream()` fits it with limma and the moderated t statistic uses the
  residual degrees of freedom. This backend does not use the dreamlet
  package. Standard errors, and so confidence intervals and
  [`run_meta_exwas`](run_meta_exwas.md), need `"voom_dream"` or
  `"DESeq2"`: the edgeR backend reports `se` as `NA`.

- min_group_donors:

  Integer. For a binary exposure, minimum complete donors required in
  each group, at least 2, for every backend. A cell type with fewer is
  skipped with a warning. Default 5.

- filter_min_count:

  Numeric. Minimum count passed to
  [`edgeR::filterByExpr`](https://rdrr.io/pkg/edgeR/man/filterByExpr.html)
  when `filter_method = "filterByExpr"`.

- filter_min_total_count:

  Numeric. Minimum total pseudobulk count for either edgeR filtering
  method.

- filter_method:

  Character. edgeR expression-filtering rule. `"fixed_support"`
  (default) requires a fixed CPM threshold in a fixed number of
  independent donors and does not use exposure labels. `"filterByExpr"`
  retains the edgeR compatibility option.

- filter_min_cpm:

  Numeric. CPM threshold for `filter_method = "fixed_support"`. Default
  1.

- filter_min_donors:

  Integer. Minimum number of independent donors meeting
  `filter_min_cpm`. Default 5.

- test_features:

  Optional character vector of feature identifiers that defines the
  reported hypothesis family. Library-size calculation, expression
  filtering, normalisation and dispersion estimation still use all
  available features; subsetting occurs only after model fitting. Every
  requested feature must pass the pre-specified expression filter in
  every tested cell type, otherwise the call fails rather than silently
  changing the requested hypothesis family. Currently supported only by
  the edgeR backend; other backends fail explicitly rather than ignoring
  it.

- robust:

  Logical. For the edgeR backend, moderate the quasi-likelihood
  dispersions with robust empirical Bayes (`glmQLFit(robust = TRUE)`).
  Default `TRUE`.

- on_error:

  Character. What to do when the backend stops with an error while it
  fits a cell type. `"stop"` (default) stops the call with an error that
  names the cell type and gives the backend's message. `"skip"` leaves
  the cell type out with a warning and records it in
  `metadata(result)$failed_celltypes`; `padj_global` then covers the
  fitted cell types only (see Details).

## Value

A `DataFrame` with one row per tested gene and cell type and the same
columns, in the same order, for every backend: `gene`, `celltype`,
`log2FC`, `se`, `statistic`, `pvalue`, `pvalue_underflow_clamped`
(`TRUE` where a p-value of exactly zero was replaced by the smallest
positive double), `padj` (BH within the cell type), `padj_global` (BH
across all tested gene-by-cell-type hypotheses), `logCPM`, `exposure`,
`n_donors`, `n_unexposed` and `n_exposed` (group sizes when the exposure
takes two values, otherwise `NA`), `min_cells` and `median_cells` (cells
per donor in the cell type), and `method`. Rows are ordered by
`padj_global`, then `pvalue`.

`logCPM` is the average log2 count per million reported by the backend:
edgeR's `logCPM` for the edgeR backend, the mean of the voom log-CPM
values for voom-dream, and
[`edgeR::aveLogCPM()`](https://rdrr.io/pkg/edgeR/man/aveLogCPM.html) of
the filtered pseudobulk counts for DESeq2.

Uncertainty fields are backend-specific: edgeR QL reports `se` as
numeric `NA` and `statistic` as the directional signed square root of
the QL F statistic; DESeq2 reports its coefficient standard error and
Wald statistic; voom-dream reports the moderated standard error
(`|log2FC / t|`) and the moderated t statistic.
`metadata(result)$parameters` records the settings, the backend, package
versions (`backend_version`: those of edgeR and limma for every backend,
with that of DESeq2 or variancePartition when that backend runs),
`se_method` and `statistic_type`; `metadata(result)$diagnostics` holds,
for each fitted cell type, the donors used, the numbers of genes before
and after filtering, the design columns and `dropped_design_columns`,
the covariate columns left out of the design as collinear (each is also
reported in a warning); for the edgeR backend also `residual_df`, the
smallest adjusted residual degrees of freedom over the fitted genes
(`df.residual.adj`). When `on_error = "skip"` has left out cell types,
`metadata(result)$failed_celltypes` is a character vector of the
backend's error messages, named by those cell types; the element is
absent when the backend failed for none.

## Details

The pseudobulk approach aggregates single-cell counts within each (donor
x cell type) stratum, creating one observation per donor per cell type.
This treats cells from the same donor as non-independent and removes the
pseudoreplication that inflates the Type I error rate of cell-level
tests (Squair et al. 2021, *Nat Commun*). It does not by itself
guarantee the error rate of the donor-level tests, which rests on the
model that the backend fits (see below). The pseudobulk counts that
enter the models are available as `SummarizedExperiment` objects from
[`donor_pseudobulk`](donor_pseudobulk.md).

The exposure variable and specified covariates enter one donor-level
design matrix. The default edgeR backend fits the edgeR v4
quasi-likelihood model, `glmQLFit(legacy = FALSE)`, which sets the
negative-binomial dispersion internally from the most highly expressed
genes and moderates the quasi-likelihood dispersions by empirical Bayes;
the exposure coefficient is tested with a quasi-likelihood F-test (Chen
et al. 2025). No separate `estimateDisp()` step is run. From edgeR
4.10.0 the method no longer takes the negative-binomial dispersion from
estimates stored in the data, but it does use the average log-CPM stored
there, which `estimateDisp()` recomputes with its common dispersion; a
fit after `estimateDisp()` therefore differs slightly from this one. The
edgeR version and `legacy = FALSE` are recorded in
`metadata(result)$parameters`. Complete-transcriptome library sizes are
retained when expression filtering or `test_features` restricts the
reported hypothesis family.

[`edgeR::glmQLFTest`](https://rdrr.io/pkg/edgeR/man/glmQLFTest.html)
does not return a coefficient standard error. Consequently, the edgeR
backend never reconstructs `se` from the ratio of the log-fold change to
the QL statistic. Its `statistic` field is a directional ranking
representation of the QL F statistic, not a Wald z or t statistic, and
must not be used to derive a coefficient confidence interval. The edgeR
result metadata records `se_method = "not_available_edgeR_QL"` and
`statistic_type = "signed_sqrt_qlf"`.

**What is delegated and what is kept.** The raw counts of each donor and
cell type are summed with
[`scrapper::aggregateAcrossCells()`](https://rdrr.io/pkg/scrapper/man/aggregateAcrossCells.html),
and the models are fitted by edgeR, DESeq2 or variancePartition and
limma. Four choices are made by exposomeSC itself, on purpose, because
they define which hypotheses are tested:

1.  The exposure is a donor-level variable from `exposureData(x)`,
    continuous or binary, and enters the design matrix together with the
    covariates; cells are never grouped by exposure.

2.  With the default rules, gene filtering does not use the exposure.
    The default edgeR rule (`filter_method = "fixed_support"`) keeps
    genes with at least `filter_min_cpm` CPM in `filter_min_donors`
    donors, and the DESeq2 and voom-dream backends keep genes detected
    in at least 20% of donors (and in at least two); which genes are
    tested then does not depend on the exposure values. With
    `filter_method = "filterByExpr"` the edgeR backend calls
    [`edgeR::filterByExpr()`](https://rdrr.io/pkg/edgeR/man/filterByExpr.html)
    with the design matrix, as `scran::pseudoBulkDGE()` does for each
    label, so the exposure enters the filter through the design.

3.  In the edgeR backend the library sizes are the column sums of the
    complete pseudobulk transcriptome, computed before filtering, and
    are kept when filtering or `test_features` reduces the tested genes.
    The voom-dream backend computes library sizes from the retained
    genes and DESeq2 uses its own size factors.

4.  `padj_global` applies the Benjamini-Hochberg procedure once across
    all tested gene-by-cell-type hypotheses, next to the
    within-cell-type `padj`.

**Cell types left out and the family of `padj_global`.** `padj_global`
adjusts over the tests of the cell types that were fitted, and
`metadata(result)$diagnostics` has one entry for each of them. A cell
type that does not meet one of the requirements below is skipped with a
warning that gives the reason, and adds no tests to `padj_global`. Each
requirement is checked for a cell type before that cell type's own model
is fitted, so the models of earlier cell types have already run: at
least `min_donors` donors with `min_cells` cells and complete exposure
and covariate values, `min_group_donors` donors in each group of a
binary exposure, an exposure that varies among the donors, and at least
one gene that passes the expression filter. Every backend makes these
checks in the same way. A covariate column that is collinear with the
exposure and the other covariates in a cell type is dropped from that
cell type's design, with a warning, and the test is not adjusted for it.
The edgeR backend also requires more than two residual degrees of
freedom; the DESeq2 and voom-dream backends do not make this check, and
for them a design with as many donors as coefficients is an error of the
backend.

An error of the backend while it fits a cell type is not such a
requirement, and by default it stops the call, as a failed exposure
stops [`run_multi_exwas`](run_multi_exwas.md): without the cell type,
`padj_global` would adjust over a smaller family than the one the call
asked for. With `on_error = "skip"` the cell type is left out with a
warning, `padj_global` covers the fitted cell types only, and
`metadata(result)$failed_celltypes` lists the cell types left out with
the backend's messages.

**What the p-values and their adjustments assume.** The p-values are
those of the backend's model of the donor pseudobulk counts, with its
empirical-Bayes moderation. They rest on that model's distributional
assumptions, most of all when donors are few and for the smallest
p-values, which are the ones an adjustment over many thousands of tests
reads. `padj` and `padj_global` are Benjamini-Hochberg adjustments of
these p-values. Each is guaranteed to keep the expected share of false
calls in its family at or below the threshold when the p-values of the
tests without an effect are valid down to the levels that it compares
them with, the smallest of which is the threshold divided by the number
of tests in the family, and when their dependence is of a kind that the
procedure allows; nothing in the result shows that this holds for a
given data set. `padj` makes each cell type a family of its own, so the
lists of several cell types read together are several families. Both
adjustments count tests, one for each gene and cell type: a list of the
genes called in any cell type is another family, and the share of false
genes in it can be larger than the share of false calls. The vignette
[`vignette("permutation-and-power", package = "exposomeSC")`](../articles/permutation-and-power.md)
fits an analysis again after permuting the exposure among the donors,
within the strata that the model adjusts for.

## References

Squair JW et al. (2021). Confronting false discoveries in single-cell
differential expression. *Nat Commun* 12:5692.
[doi:10.1038/s41467-021-25960-2](https://doi.org/10.1038/s41467-021-25960-2)

Chen Y, Chen L, Lun ATL, Baldoni PL, Smyth GK (2025). edgeR v4: powerful
differential analysis of sequencing data with expanded functionality and
improved support for small counts and larger datasets. *Nucleic Acids
Research* 53(2):gkaf018.
[doi:10.1093/nar/gkaf018](https://doi.org/10.1093/nar/gkaf018)

Hoffman GE, Roussos P (2021). Dream: powerful differential expression
analysis for repeated measures designs. *Bioinformatics* 37(2):192–201.
[doi:10.1093/bioinformatics/btaa687](https://doi.org/10.1093/bioinformatics/btaa687)

Hoffman GE, Schadt EE (2016). variancePartition: interpreting drivers of
variation in complex gene expression studies. *BMC Bioinformatics*
17:483.
[doi:10.1186/s12859-016-1323-z](https://doi.org/10.1186/s12859-016-1323-z)

## See also

[`donor_pseudobulk`](donor_pseudobulk.md) for the pseudobulk counts,
[`run_multi_exwas`](run_multi_exwas.md) for several exposures.

## Examples

``` r
library(SingleCellExperiment)
library(S4Vectors)
set.seed(1)
counts <- matrix(rpois(5000, 8), nrow = 50,
    dimnames = list(paste0("G", 1:50), paste0("c", 1:100)))
sce <- SingleCellExperiment(assays = list(counts = counts),
    colData = DataFrame(cell_id = paste0("c", 1:100),
        donor_id = rep(paste0("D", 1:5), each = 20),
        cell_type = rep(c("Mono", "NK"), 50)))
exp_mat <- matrix(rnorm(15), nrow = 5,
    dimnames = list(paste0("D", 1:5), c("E1", "E2", "E3")))
scee <- build_scee(sce, exp_mat, sample_col = "donor_id")
result <- run_sc_exwas(scee, exposure = "E1",
    celltype_col = "cell_type", min_cells = 5L)
head(result)
#> DataFrame with 6 rows and 17 columns
#>          gene    celltype    log2FC        se statistic      pvalue
#>   <character> <character> <numeric> <numeric> <numeric>   <numeric>
#> 1         G30          NK -0.274903        NA  -4.36521 0.000385337
#> 2         G32        Mono  0.239709        NA   4.42734 0.000431488
#> 3         G22          NK -0.335454        NA  -4.07881 0.000724244
#> 4         G42          NK  0.173579        NA   2.62443 0.017338878
#> 5          G1          NK -0.192264        NA  -2.43200 0.025856685
#> 6         G10        Mono  0.224625        NA   2.42016 0.027904356
#>   pvalue_underflow_clamped      padj padj_global    logCPM    exposure
#>                  <logical> <numeric>   <numeric> <numeric> <character>
#> 1                    FALSE 0.0181061   0.0215744   14.4285          E1
#> 2                    FALSE 0.0215744   0.0215744   14.3766          E1
#> 3                    FALSE 0.0181061   0.0241415   14.2140          E1
#> 4                    FALSE 0.2889813   0.4334720   14.4099          E1
#> 5                    FALSE 0.3232086   0.4650726   14.2384          E1
#> 6                    FALSE 0.5278257   0.4650726   14.2152          E1
#>    n_donors n_unexposed n_exposed min_cells median_cells          method
#>   <integer>   <integer> <integer> <integer>    <numeric>     <character>
#> 1         5          NA        NA        10           10 edgeR_robust_QL
#> 2         5          NA        NA        10           10 edgeR_robust_QL
#> 3         5          NA        NA        10           10 edgeR_robust_QL
#> 4         5          NA        NA        10           10 edgeR_robust_QL
#> 5         5          NA        NA        10           10 edgeR_robust_QL
#> 6         5          NA        NA        10           10 edgeR_robust_QL
metadata(result)$parameters$statistic_type
#> [1] "signed_sqrt_qlf"
```
