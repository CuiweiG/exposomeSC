# exposomeSC

*Pseudobulk differential expression of a donor-level exposure, per cell
type, in multi-donor single-cell RNA-seq*

## What it does

`exposomeSC` tests a donor-level exposure, such as smoking status or the
plasma level of a compound, for association with gene expression within
each cell type of a single-cell RNA-seq cohort in which each donor
contributes many cells. The exposure is a property of the donor, so
cells from one donor are measurements of the same unit rather than
independent replicates. The package therefore sums the raw counts of
each donor and cell type and fits one model per cell type, by default a
robust edgeR quasi-likelihood model, with the donor as the unit of
inference. It tests one exposure at a time;
[`run_multi_exwas()`](reference/run_multi_exwas.md) tests several in
turn and adjusts across all of them.

![Expression of one gene in single cells and in donor sums, and the test
results of each cell type, in the airway example
data](reference/figures/readme_donor_unit.png)

> **Figure 1 \| The donor is the unit of analysis.** The first analysis
> below, run on the 352 airway cells of the shipped data set. (**a**)
> *IL1R2*, the gene with the smallest *p*-value in basal cells. Each
> grey point is one of the 120 basal cells, ten from each of the 12
> donors, and in 95 of them the gene has a count of zero; each large
> point is a donor’s summed counts, as counts per million.
> [`run_sc_exwas()`](reference/run_sc_exwas.md) models these 12 donor
> sums, six against six, not the cells. (**b**) The test of each gene in
> each cell type, 10,708 to 11,139 genes per cell type; the seven
> labelled genes have a `padj_global` below 0.05. With 12 donors the
> data set shows how the functions work and supports no conclusion about
> smoking. The figure is drawn by `inst/scripts/make_readme_figure.R`.
> Data: the cells of Goldfarbmuren *et al.* (2020) in the Human Lung
> Cell Atlas of Sikkema *et al.* (2023); see [HLCA data
> provenance](#hlca-data-provenance).

It is written for an environmental-health or exposome analyst, or a
single-cell analyst given a table of donor exposures, who has an
annotated `SingleCellExperiment` with raw counts and asks which genes,
in which cell types, vary with an exposure after adjustment for a few
covariates.

The current code has three design limits:

- exposures and covariates are columns of one numeric donor-by-variable
  matrix, so a factor with more than two levels has to be coded as
  numeric columns;
- each donor contributes one sample; repeated samples of a donor are not
  modelled;
- the pseudobulk models have fixed effects only: the voom-dream backend
  fits no random effect, so a batch or site enters as fixed covariate
  columns (the cell-level model of
  [`run_sc_exwas_glmm()`](reference/run_sc_exwas_glmm.md) has random
  intercepts for the donor and for the donor within a cell type only).

Standard errors, and so confidence intervals and
[`run_meta_exwas()`](reference/run_meta_exwas.md), need
`method = "voom_dream"` or `method = "DESeq2"`; the default edgeR
backend reports `se` as `NA`.

### When another tool fits better

- dreamlet, for repeated measures, batch or site random effects or
  multi-level factors: it fits precision-weighted linear mixed models to
  pseudobulk counts.
- muscat, for comparisons between groups or conditions: `pbDS()` runs
  edgeR, DESeq2 or limma per cluster with a design and a coefficient or
  contrast.
- `scran::pseudoBulkDGE()`, for an analysis inside the multi-sample
  workflow of *Orchestrating Single-Cell Analysis with Bioconductor*: it
  fits edgeR or voom per label with a formula design.
- crumblr or `speckle::propeller()`, for differences in cell-type
  composition rather than expression.
- rexposome or `tidyexposomics`, for exposome studies without
  single-cell data: they test exposures against health outcomes
  (rexposome) or omics data in a `MultiAssayExperiment`
  (`tidyexposomics`).

The case study the package was built around is smoking in the integrated
Human Lung Cell Atlas, and a small part of those data is shipped with
it. The output in the next section is from one run of its code on that
part; the tables and figures of the vignettes are computed from the
shipped data when they are built.

## A first analysis

The package ships a small real data set: 352 tracheal epithelial cells
from 12 donors of the Human Lung Cell Atlas, six heavy smokers and six
never smokers, with up to 10 basal, secretory and multiciliated-lineage
cells per donor.
[`?hlca_airway_subset`](reference/hlca_airway_subset.md) gives its
source, licence and selection rule. The data set shows how the functions
are called on real counts; with 12 donors and at most 10 cells per donor
and cell type it is far too small to support conclusions about smoking.
A second real data set,
[`?incov_pbmc_subset`](reference/incov_pbmc_subset.md), holds blood
cells of 43 patients with their surface proteins, plasma metabolites and
plasma levels of exogenous compounds, for the functions that need those.

``` r

library(exposomeSC)

scee <- readRDS(system.file("extdata", "hlca_airway_subset.rds",
    package = "exposomeSC"))
scee

fit <- run_sc_exwas(scee,
    exposure = "smoking",
    covariates = "chemistry_v3")

head(fit[order(fit$pvalue),
         c("gene", "celltype", "log2FC", "statistic", "pvalue", "padj_global")])
```

With R 4.6.1, edgeR 4.99.10 and limma 3.99.3, `scee` and the last call
print:

``` text
class: SingleCellExposomeExperiment
dim: 20111 352
metadata(1): source
assays(1): counts
rownames(20111): ENSG00000000003 ENSG00000000419 ... ENSG00000283103
  ENSG00000283125
rowData names(1): symbol
colnames(352): TCTTCCTTCAGAGCAG_T101 CTACTATCAACGGGTA_T101 ...
  CCTCTAGAGCAAGCCA_T90 CCTCATGGTCTACATG_T90
colData names(4): donor_id cell_type assay hlca_donor_id
reducedDimNames(0):
mainExpName: NULL
altExpNames(0):
exposureData(12 samples x 4 exposures): smoking, chemistry_v3, age, sex_male
sampleColumn: donor_id

DataFrame with 6 rows and 6 columns
             gene              celltype    log2FC statistic      pvalue
      <character>           <character> <numeric> <numeric>   <numeric>
1 ENSG00000115590                 Basal   2.96110   6.37915 5.17735e-07
2 ENSG00000130164 Multiciliated lineage   1.33962   6.01446 1.52521e-06
3 ENSG00000231683 Multiciliated lineage   2.30558   5.79025 1.98558e-06
4 ENSG00000138061                 Basal   5.97497   6.43537 2.86266e-06
5 ENSG00000151338 Multiciliated lineage   2.05317   5.50351 5.04406e-06
6 ENSG00000148965             Secretory  -3.46544  -5.41085 8.61588e-06
  padj_global
    <numeric>
1   0.0170283
2   0.0217686
3   0.0217686
4   0.0235382
5   0.0331798
6   0.0472294
```

The object was made by [`build_scee()`](reference/build_scee.md), which
checks that every donor in the cells has a row in the exposure matrix
and that every row belongs to a donor with cells; the script that made
the file checks that its counts are non-negative whole numbers.
[`run_sc_exwas()`](reference/run_sc_exwas.md) returns one row per gene
and cell type, with `padj_global` adjusted across the whole
gene-by-cell-type family.

For the default edgeR backend, `se` is `NA` by design: the
quasi-likelihood F test supplies no coefficient standard error, and
`statistic` is the signed square root of that F statistic, a ranking
quantity rather than a Wald statistic.

## Installation

``` r

# From Bioconductor. Until Bioconductor 3.25 is released, exposomeSC is
# only in the development version, which needs R-devel:
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install("exposomeSC")

# Development version from GitHub:
BiocManager::install("CuiweiG/exposomeSC")
```

## What the estimate is

The primary estimand is the adjusted association between a donor-level
exposure and relative expression *within a cell type*. The workflow:

1.  takes raw counts and the donor of each cell from a container that
    has checked the donors against the exposure table;
2.  aggregates the sparse matrix by donor and cell type;
3.  retains the complete target-cell-type transcriptome library size;
4.  fixes expression support without inspecting exposure labels;
5.  applies TMM normalisation and robust edgeR quasi-likelihood
    inference;
6.  checks group support, design rank and numerical estimability; and
7.  adjusts across the full feature-by-cell-type hypothesis family.

The functions sum the counts as they are given. When the counts assay
holds values that are not whole numbers, as after normalisation, they
warn and give the share of such values; counts that were corrected but
kept whole are not detected. In both cases the models are not the ones
described here.

Cell-type composition is a separate relative-composition outcome. It is
not an offset for the primary expression estimand, and captured cell
proportions are not absolute tissue abundance.

## Functions

| Group | Functions |
|----|----|
| Container | [`build_scee()`](reference/build_scee.md), [`as_scee()`](reference/as_scee.md) (from a rexposome `ExposomeSet`), [`seurat_to_exposure()`](reference/seurat_to_exposure.md), [`exposure_impute_lod()`](reference/exposure_impute_lod.md); accessors [`exposureData()`](reference/SCEE-accessors.md), [`exposureInfo()`](reference/SCEE-accessors.md), [`exposureVariables()`](reference/SCEE-accessors.md), [`sampleColumn()`](reference/SCEE-accessors.md), [`cellSampleMap()`](reference/SCEE-accessors.md) |
| Primary analysis | [`run_sc_exwas()`](reference/run_sc_exwas.md) (edgeR backend; DESeq2, or limma-voom with fixed effects only, instead), [`donor_pseudobulk()`](reference/donor_pseudobulk.md), [`run_sc_exwas_pb_offset()`](reference/run_sc_exwas_pb_offset.md), [`run_multi_exwas()`](reference/run_multi_exwas.md), [`run_sc_exwas_glmm()`](reference/run_sc_exwas_glmm.md), [`run_meta_exwas()`](reference/run_meta_exwas.md) |
| Design | [`estimate_power()`](reference/estimate_power.md) (approximate: normal distribution, known dispersion) |
| Exposure modelling | [`run_dose_response()`](reference/run_dose_response.md), [`run_dose_response_gam()`](reference/run_dose_response_gam.md), [`run_interaction_test()`](reference/run_interaction_test.md), [`run_mixture_qgcomp()`](reference/run_mixture_qgcomp.md), [`run_sc_mixture()`](reference/run_sc_mixture.md) |
| Composition | [`run_exposure_composition()`](reference/run_exposure_composition.md) |
| Downstream | [`run_gsea()`](reference/run_gsea.md), [`run_cell_coupling()`](reference/run_cell_coupling.md) |
| Cross-omic networks (exploratory) | [`simulate_crossomic_network()`](reference/simulate_crossomic_network.md), [`run_celltype_network()`](reference/run_celltype_network.md), [`run_exposure_network()`](reference/run_exposure_network.md), [`run_comparative_network()`](reference/run_comparative_network.md) and their plots |

The network functions fit sparse Gaussian graphical models with the
graphical lasso and the collaborative graphical lasso. An edge is a
summary under that model for the donors analysed, not a tested
conditional independence, and
[`run_comparative_network()`](reference/run_comparative_network.md)
describes the differences between networks without testing them. The
package estimates associations; it does not supply causal
identification.

## HLCA data provenance

The airway data come from the integrated HLCA collection of Sikkema *et
al.* (2023), distributed under CC BY 4.0 through CZ CELLxGENE.

| Item | Pinned source |
|----|----|
| Publication | [Sikkema *et al.*, *Nature Medicine* (2023)](https://doi.org/10.1038/s41591-023-02327-2) |
| CELLxGENE collection | [Integrated Human Lung Cell Atlas](https://cellxgene.cziscience.com/collections/6f6d381a-7701-4781-935c-db10d30de293) |
| Exact H5AD asset | [688185ad-11c2-4172-a53a-f4f1f4076860.h5ad](https://datasets.cellxgene.cziscience.com/688185ad-11c2-4172-a53a-f4f1f4076860.h5ad) |
| Count layer | `/raw/X`; `/X` is not used for count modelling |
| H5AD SHA-256 | `1cbdde1e513a31bdb6a3f70296e2d0612760d2af4032e239c94596ea87b44007` |

The example data set shipped with the package,
`inst/extdata/hlca_airway_subset.rds`, is taken from this file: 352
cells of 12 donors of its study `Seibold_2020`, which is [Goldfarbmuren
*et al.*, *Nature Communications*
(2020)](https://doi.org/10.1038/s41467-020-16239-z).
`inst/scripts/make_hlca_airway_subset.R` checks the size and the SHA-256
of the H5AD and makes the subset from it; cells and genes are selected
and the counts are unchanged. The subset is redistributed under the same
CC BY 4.0 licence.

The scripts that prepare the full ever- versus never-smoking analysis
object are installed with the package, in the directory that
`system.file("scripts", package = "exposomeSC")` returns. `fetch_hlca.R`
rejects a missing raw layer, a changed asset size, and non-finite,
negative or non-integer values. Each script takes the paths of its
inputs and of its output as arguments; `create_hlca_input_manifest.R`
takes first the directory, here `.`, in which it writes
`hlca_input_manifest.rds` and `hlca_input_manifest.csv`. With the pinned
H5AD downloaded as `hlca_core.h5ad`:

``` sh
scripts=$(Rscript -e 'cat(system.file("scripts", package = "exposomeSC"))')
Rscript "$scripts/fetch_hlca.R" hlca_core.h5ad hlca_smoking_scee.rds
Rscript "$scripts/extract_hlca_design_metadata.R" hlca_core.h5ad \
    hlca_design_metadata.rds
Rscript "$scripts/extract_hlca_feature_metadata.R" hlca_core.h5ad \
    hlca_feature_metadata.rds
Rscript "$scripts/create_hlca_input_manifest.R" . hlca_core.h5ad \
    hlca_smoking_scee.rds hlca_design_metadata.rds hlca_feature_metadata.rds
```

The scripts need rhdf5, zellkonverter, AnnotationDbi, org.Hs.eg.db and
digest, which the package itself does not depend on.

## INCOV data provenance

The second data set, `inst/extdata/incov_pbmc_subset.rds`, is taken from
the INCOV cohort of [Su *et al.*, *Cell*
(2020)](https://doi.org/10.1016/j.cell.2020.10.037): 1,032 blood
mononuclear cells of 43 patients with COVID-19 at their first blood
draw, with the counts of 192 antibodies for the same cells (four of them
isotype controls), 182 plasma metabolites and the plasma levels of 13
compounds of exogenous origin.

| Item | Source |
|----|----|
| Clinical records, plasma metabolites | Table S1 of [Mendeley Data, doi:10.17632/tzydswhhb5.5](https://doi.org/10.17632/tzydswhhb5.5), version 5, CC BY 4.0 |
| Single-cell genes and surface proteins | [ArrayExpress E-MTAB-9357](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-9357), redistributed under CC BY 4.0 with the permission of the authors who deposited it |

`inst/scripts/make_incov_pbmc_subset.R` checks the size and the SHA-256
of the 88 input files, recovers the counts from the logarithms that the
archive holds, assigns monocytes and T cells by gates on surface
proteins and marker genes, and draws the cells;
[`?incov_pbmc_subset`](reference/incov_pbmc_subset.md) describes each
step. It takes the folder with the input files and the output file as
arguments and needs data.table and R.utils.

## Documentation

- [exposomeSC](vignettes/exposomeSC.Rmd): the container, the association
  model and the further analyses, each run on one of the two real data
  sets of the package
- [Network tutorial](vignettes/network-tutorial.Rmd): exploratory
  cross-omic networks of two cell types and plasma metabolites, and
  their descriptive comparison, run on the INCOV data
- [Permutation and power](vignettes/permutation-and-power.Rmd): checks
  of a result on the airway data, by permuting the exposure among the
  donors and by a second backend, the two adjustments of the p-values,
  and a power approximation

On every push to `main`, GitHub Actions run `R CMD check` on Linux,
macOS and Windows, `BiocCheck`, the test coverage and a check of the
citation, the links and the spelling; the workflows are in
`.github/workflows`.

## Key references

- Benjamini Y, Hochberg Y (1995). Controlling the false discovery rate:
  a practical and powerful approach to multiple testing. *Journal of the
  Royal Statistical Society, Series B* 57(1):289-300.
  <doi:10.1111/j.2517-6161.1995.tb02031.x>
- Chen Y, Chen L, Lun ATL, Baldoni PL, Smyth GK (2025). edgeR v4:
  powerful differential analysis of sequencing data with expanded
  functionality and improved support for small counts and larger
  datasets. *Nucleic Acids Research* 53(2):gkaf018.
  <doi:10.1093/nar/gkaf018>
- Goldfarbmuren KC, Jackson ND, Sajuthi SP, *et al.* (2020). Dissecting
  the cellular specificity of smoking effects and reconstructing
  lineages in the human airway epithelium. *Nature Communications*
  11:2485. <doi:10.1038/s41467-020-16239-z>
- Sikkema L, Ramírez-Suástegui C, Strobl DC, *et al.* (2023). An
  integrated cell atlas of the lung in health and disease. *Nature
  Medicine* 29(6):1563-1577. <doi:10.1038/s41591-023-02327-2>
- Squair JW, Gautier M, Kathe C, *et al.* (2021). Confronting false
  discoveries in single-cell differential expression. *Nature
  Communications* 12:5692. <doi:10.1038/s41467-021-25960-2>
- Su Y, Chen D, Yuan D, *et al.* (2020). Multi-omics resolves a sharp
  disease-state shift between mild and moderate COVID-19. *Cell*
  183(6):1479-1495.e20. <doi:10.1016/j.cell.2020.10.037>

## Licence and citation

The code and the documentation of the package are under Artistic-2.0.
The two data files in `inst/extdata` are not: they are parts of the data
of others and are redistributed under CC BY 4.0.
`hlca_airway_subset.rds` keeps the licence of the atlas. In
`incov_pbmc_subset.rds` the clinical records and plasma measurements are
under CC BY 4.0 as published on Mendeley Data, and for the single-cell
counts, from ArrayExpress E-MTAB-9357, the authors who deposited them
gave this permission on 21 November 2026:

> The single-cell values from E-MTAB-9357 included in exposomeSC may be
> used and redistributed under CC BY 4.0, with citation of Su et
> al. (2020).

The two provenance sections above and the help pages of the data sets
name the sources and the publications to cite.

To cite the package, use `citation("exposomeSC")`: it gives the
Bioconductor DOI,
[10.18129/B9.bioc.exposomeSC](https://doi.org/10.18129/B9.bioc.exposomeSC),
and the version installed. When you use the shipped data sets, please
cite their primary publications as well.
