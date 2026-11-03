
# DANDELIONdev

`DANDELIONdev` is an R package for prioritizing candidate disease
proximal genes from distal association signals and gene-level burden
statistics. The package is designed around a staged workflow that starts
from a distal-to-proximal trans-association matrix, summarizes supported
peripheral-to-mediation relationships, annotates the resulting pairs,
and optionally extracts multi-step gene chains for downstream
interpretation. Both SNP-based and gene-based analyses are supported
through a unified interface.

## Origin and maintenance

[DANDELION](https://github.com/mxxptian/DANDELION) implements the framework
described in Salamone, I. M., Tian, P., Qi, Z., et al.,
*Cell* **189**, 5250-5265.e11 (2026),
[doi:10.1016/j.cell.2026.07.034](https://doi.org/10.1016/j.cell.2026.07.034).

The original R implementation was developed by Peixin Tian.

This repository is maintained by Qilong Tan in the Liu Lab,
University of Chicago.

## Installation

``` r
# install.packages("remotes")
remotes::install_github("hmutanqilong/DANDELIONdev")

# optional: install from a local package directory
remotes::install_local(".")
```

HDMT (>= 1.0.5) is required only when using `method = "MDACT"` in
`med_gene()` or `dandelion()`. It is listed in `Suggests` and is not installed
by the default `remotes::install_github()` call. After installing DANDELIONdev,
install [HDMT from CRAN](https://CRAN.R-project.org/package=HDMT):

```r
install.packages("HDMT")
```

The default `method = "DACT"` does not require HDMT. There is no need to call
`library(HDMT)` separately; DANDELIONdev calls it through its namespace.

## Input objects and required columns

The package expects:

- `p_trans`: a numeric matrix with non-empty row and column names. Rows
  represent candidate disease proximal genes (`med_gene`) and columns
  represent peripheral candidates.
- `p_burden`: a named numeric vector or a data frame with gene and
  p-value columns. For a data frame input, `burden_gene_col` and
  `burden_p_col` must identify the gene and p-value columns.
- `gene_info`: a data frame with at least `Chromosome`, `start`, `end`,
  and a gene identifier column specified through `gene_id_col`.
- `snp_info`: required in SNP mode, with columns `SNP`, `SNPChr`, and
  `SNPPos`.

## Conceptual workflow

The core workflow consists of four stages:

1.  `med_gene()` identifies significant distal-to-proximal mediation
    targets from a trans-association p-value matrix and burden
    statistics.
2.  `calc_pair()` converts the mediation results into pair-level summary
    tables.
3.  `annotation()` adds biological annotations in either SNP mode or
    GENE mode.
4.  `find_gene_chain()` builds directed graphs from annotated pairs and
    extracts multi-step chains.

For convenience, `dandelion()` wraps the first two stages, `med_gene()`
and `calc_pair()`, into a single call.

## Built-in annotation data

The package ships with:

- `gene_position_hg19` from GENCODE v19
- `gene_position_hg38` from GENCODE v26

Additional scripts for generating GENCODE v48 comparison objects are
provided in `data-raw/`. Pre-generated v48 comparison datasets are kept
in `data-raw/output/` for repository use only and are not shipped as
built-in package data.

## Major updates in this refactor

- The workflow is now organized as
  `med_gene() -> calc_pair() -> annotation() -> find_gene_chain()`.
- `med_gene()` now uses shared finite filtering by default while
  preserving row alignment.
- Public inputs were standardized to `gene_info`, `gene_id_col`,
  `snp_info`, and `cis_gene_anno`.
- SNP-mode and GENE-mode annotation are handled in explicit annotation
  functions.
- Loci collapsing is now an annotation-stage post-processing step with
  configurable logging.
- `find_gene_chain()` was added to summarize multi-step mediator chains.
- Parallel execution and progress reporting are handled through a
  centralized backend layer.
- The refactor is now packaged as an R package with built-in datasets
  and reproducible `data-raw` scripts.

## Example datasets

``` r
data(toy_gene_example, package = "DANDELIONdev")
data(toy_snp_example, package = "DANDELIONdev")
```

- `toy_gene_example` is intended for the staged GENE-mode workflow.
- `toy_snp_example` is intended for the staged SNP-mode workflow.

## Staged workflow: GENE mode

The staged workflow is explicit by design. `med_gene()` identifies
significant mediation targets, `calc_pair()` summarizes retained pairs,
`annotation_gene()` adds GENE-mode annotations, and `find_gene_chain()`
extracts higher-order relationships from annotated pairs.

``` r
# data(gene_position_hg19, package = "DANDELIONdev")
# step1_gene <- med_gene(
#   p_trans = toy_gene_example$p_trans,
#   p_burden = toy_gene_example$p_burden,
#   burden_gene_col = "gene_name",
#   burden_p_col = "p_value",
#   gene_info = gene_position_hg19,
#   gene_id_col = "gene_name",
#   periph_candidates = colnames(toy_gene_example$p_trans),
#   periph_mode = "GENE",
#   n_cores = 1
# )
# step2_gene <- calc_pair(
#   mat_sig = step1_gene$mat.sig,
#   mat_p = step1_gene$mat.p,
#   p_burden = toy_gene_example$p_burden,
#   periph_candidates = step1_gene$periph_candidate,
#   periph_mode = "GENE",
#   burden_gene_col = "gene_name",
#   burden_p_col = "p_value",
#   show_progress = FALSE
# )
# step3_gene <- annotation_gene(
#   calc_result = step2_gene,
#   gene_info = gene_position_hg19,
#   gene_id_col = "gene_name",
#   symbol_col = "gene_name",
#   show_progress = FALSE
# )
# chains_gene <- find_gene_chain(
#   annotation_result = step3_gene,
#   table = "pairs_annotated"
# )
```

## Staged workflow: SNP mode

In SNP mode, the annotated output typically adds SNP-centered columns
such as `periph_anno`, `cis_gene_all`, `cis_gene_n`, `nearest_dist_bp`,
and `anno_type`. When `cis_gene_anno` is available, annotation is
performed using the supplied cis-gene relationships. If cis-gene
annotation is missing or unresolved, the function falls back to
nearest-TSS annotation.

``` r
# data(gene_position_hg19, package = "DANDELIONdev")
# step1_snp <- med_gene(
#   p_trans = toy_snp_example$p_trans,
#   p_burden = toy_snp_example$p_burden,
#   burden_gene_col = "gene_name",
#   burden_p_col = "p_value",
#   gene_info = gene_position_hg19,
#   gene_id_col = "gene_name",
#   periph_candidates = colnames(toy_snp_example$p_trans),
#   periph_mode = "SNP",
#   snp_info = toy_snp_example$snp_info_hg19,
#   n_cores = 1
# )
# step2_snp <- calc_pair(
#   mat_sig = step1_snp$mat.sig,
#   mat_p = step1_snp$mat.p,
#   p_burden = toy_snp_example$p_burden,
#   periph_candidates = step1_snp$periph_candidate,
#   periph_mode = "SNP",
#   burden_gene_col = "gene_name",
#   burden_p_col = "p_value",
#   show_progress = FALSE
# )
# step3_snp <- annotation_snp(
#   calc_result = step2_snp,
#   cis_gene_anno = toy_snp_example$cis_gene_anno,
#   snp_info = toy_snp_example$snp_info_hg19,
#   gene_info = gene_position_hg19,
#   gene_id_col = "gene_name",
#   show_progress = FALSE
# )
# chains_snp <- find_gene_chain(
#   annotation_result = step3_snp,
#   table = "pairs_annotated"
# )
```

## One-step workflow with `dandelion()`

`dandelion()` only covers the first two stages, `med_gene()` and
`calc_pair()`. Annotation and chain extraction remain explicit
downstream steps.

### GENE mode

``` r
# data(gene_position_hg19, package = "DANDELIONdev")
# fit_gene <- dandelion(
#   p_trans = toy_gene_example$p_trans,
#   p_burden = toy_gene_example$p_burden,
#   burden_gene_col = "gene_name",
#   burden_p_col = "p_value",
#   gene_info = gene_position_hg19,
#   gene_id_col = "gene_name",
#   periph_candidates = colnames(toy_gene_example$p_trans),
#   periph_mode = "GENE",
#   n_cores = 1
# )
# anno_gene <- annotation(
#   calc_result = fit_gene$calc_result,
#   periph_mode = "GENE",
#   gene_info = gene_position_hg19,
#   gene_id_col = "gene_name",
#   symbol_col = "gene_name",
#   show_progress = FALSE
# )
# chains_gene <- find_gene_chain(annotation_result = anno_gene)
```

### SNP mode

``` r
# data(gene_position_hg19, package = "DANDELIONdev")
# fit_snp <- dandelion(
#   p_trans = toy_snp_example$p_trans,
#   p_burden = toy_snp_example$p_burden,
#   burden_gene_col = "gene_name",
#   burden_p_col = "p_value",
#   gene_info = gene_position_hg19,
#   gene_id_col = "gene_name",
#   periph_candidates = colnames(toy_snp_example$p_trans),
#   periph_mode = "SNP",
#   snp_info = toy_snp_example$snp_info_hg19,
#   n_cores = 1
# )
# anno_snp <- annotation(
#   calc_result = fit_snp$calc_result,
#   periph_mode = "SNP",
#   cis_gene_anno = toy_snp_example$cis_gene_anno,
#   snp_info = toy_snp_example$snp_info_hg19,
#   gene_info = gene_position_hg19,
#   gene_id_col = "gene_name",
#   show_progress = FALSE
# )
# chains_snp <- find_gene_chain(annotation_result = anno_snp)
```

## Empty-result behavior

If no peripheral candidates are retained after the mediation scan,
`dandelion()` returns a structurally valid but empty `calc_result`
rather than failing. This allows downstream calls to `annotation()` and
`find_gene_chain()` to proceed consistently in empty-result scenarios.

## Main functions

- `med_gene()`
- `calc_pair()`
- `annotation_gene()`
- `annotation_snp()`
- `annotation()`
- `find_gene_chain()`
- `dandelion()`

## Optional MDACT and reusable FDR thresholds

The default remains DACT, including its existing result structure. Explicitly
set method = "MDACT" to use HDMT null-proportion estimation, the M-DACT composite
null CDF, and the same per-exposure qvalue procedure. Install the optional HDMT
package (>= 1.0.5) before using MDACT. Only HDMT's proportion estimator is used.
Building from source requires a C++ compiler (Rtools on Windows) for Rcpp routines.

~~~r
fit <- dandelion(
  p_trans = perturb_pmat, p_burden = burden_data,
  burden_gene_col = "gene_id", burden_p_col = "p_value",
  gene_info = gencode, gene_id_col = "gene_id",
  periph_candidates = periph_candidates, periph_mode = "GENE",
  method = "MDACT", target_fdr = 0.1, dist = 5e6,
  burden_threshold = 2.7e-6
)
anno <- annotation_gene(fit$calc_pair, gene_info = gencode,
                        gene_id_col = "gene_id", symbol_col = "gene_name")
gene_pairs <- anno$gene_pair_annotated

fit_005 <- update_fdr(fit, target_fdr = 0.05)
anno_005 <- annotation_gene(fit_005$calc_pair, gene_info = gencode,
                            gene_id_col = "gene_id", symbol_col = "gene_name")
~~~

MDACT gene_pairs adds only DANDELION_qvalue. DANDELION_pval remains the
**uncalibrated joint score**, not the calibrated P or q-value. Selection uses
DANDELION_qvalue <= target_fdr; no additional marginal-P filter is applied.
The score is method-specific and need not equal the legacy DACT score.

The full MDACT med_result contains mat.p (score), mat.p_calibrated, mat.q,
mat.sig, method, and per-exposure diagnostics. Matrices retain nonsignificant
tested pairs and use NA for untested/failed cells. Diagnostics record null
proportions, qvalue pi0 and retry status, CDF repair, and estimator warnings.
An estimation failure produces a warning and a failed diagnostic row, with no
discoveries for that exposure. No statistical method is substituted.
SNP mode uses the same core; use annotation_snp() for SNP annotations.

update_fdr() returns a new result and leaves the input unchanged. MDACT reuses
saved q-values; tightening and relaxing thresholds both work. Re-run annotation
on the new calc_pair to regenerate regions consistently. Save the **complete**
fit with saveRDS() to reuse results in another session. A filtered pair table
alone cannot recover excluded pairs. Input data, candidates and method must
remain unchanged.

For legacy DACT fits, which do not store q-values, pass the original burden input:

~~~r
legacy_005 <- update_fdr(legacy_fit, 0.05, p_burden = burden_data)
~~~

This recalculates only per-exposure q-values from the full saved mat.p and
rebuilds summaries. The legacy output schema remains unchanged.

### Method references

Please also acknowledge the original
[DANDELION repository](https://github.com/mxxptian/DANDELION), its
[archived software release](https://doi.org/10.5281/zenodo.19911607), and the
associated study: Salamone, I. M., Tian, P., Qi, Z., et al. (2026).
*Trans-regulatory gene mapping prioritizes disease drivers in asthma*.
Cell, **189**(17), 5250-5265.e11.
[doi:10.1016/j.cell.2026.07.034](https://doi.org/10.1016/j.cell.2026.07.034).

The original DACT framework is described in:

- Liu, Z., Shen, J., Barfield, R., Schwartz, J., Baccarelli, A. A., and Lin, X.
  (2022). *Large-Scale Hypothesis Testing for Causal Mediation Effects with
  Applications in Genome-wide Epigenetic Studies*. Journal of the American
  Statistical Association, **117**(537), 67-81.
  [doi:10.1080/01621459.2021.1914634](https://doi.org/10.1080/01621459.2021.1914634).

When reporting results obtained with `method = "MDACT"`, cite the M-DACT
method and acknowledge the HDMT null-proportion estimator used in this implementation:

- **M-DACT:** Yang, H., Liu, Z., Wang, R., Lai, E.-Y., Schwartz, J., Baccarelli,
  A. A., Huang, Y.-T., and Lin, X. (2025). *Causal Mediation Analysis for
  Integrating Exposure, Genomic, and Phenotype Data*. Annual Review of Statistics
  and Its Application, **12**, 337-360.
  [doi:10.1146/annurev-statistics-040622-031653](https://doi.org/10.1146/annurev-statistics-040622-031653).
  Section 3.2.3 introduces the modified divide-aggregate composite-null test
  (M-DACT); equations 7-8 describe its null-distribution calibration.
- **HDMT null-proportion estimation:** Dai, J. Y., Stanford, J. L., and LeBlanc,
  M. (2022). *A Multiple-Testing Procedure for High-Dimensional Mediation
  Hypotheses*. Journal of the American Statistical Association, **117**(537),
  198-213. [doi:10.1080/01621459.2020.1765785](https://doi.org/10.1080/01621459.2020.1765785).
  DANDELIONdev calls `HDMT::null_estimation()` to estimate the three component-null
  proportions. It does not use HDMT's complete testing procedure; final q-values
  are calculated with the existing per-exposure `qvalue` workflow.

The implementation uses analytic integrals and empirical marginal averages,
retains exact zero weights, and records finite-sample bounded cumulative-maximum
CDF repairs. Final selection uses per-exposure qvalue. DPG counts deduplicate
selected target genes; they are not a separate gene-level test.

The local runner validation/run_gene_validation.R uses GENE FDR = 0.1 for the
primary comparison and 0.05 for threshold-update consistency. Real datasets and
generated outputs are not bundled.

### Region annotations

Both annotation modes merge peripheral gene intervals on the same chromosome
when the next interval starts at most loci_window bases beyond the current
region's rightmost end (default 500 kb, inclusive). Merging is transitive, so a
region can span more than 500 kb. SNP mode uses the annotated peripheral genes'
coordinates. The region column retains sorted, unique names joined by a pipe,
such as A|B|C. Version 0.1.4 changes region membership only; saved statistical
results can be re-annotated without rerunning DACT or MDACT.
