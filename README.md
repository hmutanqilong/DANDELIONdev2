# DANDELIONdev2

DANDELIONdev2 integrates **GBAT as stage 1** and **DANDELION mediation as
stage 2** in one R package. GBAT estimates cis-genetic expression predictors
from genotype and expression data and tests their trans associations.
DANDELION combines those complete trans P values with gene-level burden
statistics to prioritize candidate disease proximal genes.

The stages remain independently callable:

```text
Genotypes + expression
    -> run_gbat()
    -> as_dandelion_input()
    + burden statistics
    -> dandelion()
    -> annotation()
    -> find_gene_chain()
```

This is an independent package: it can be installed alongside DANDELIONdev.
Existing SNP/GENE mediation inputs and the DACT/MDACT interfaces remain available.

## Installation

R >= 4.4.1 is required. This repository is private; GitHub authentication with
repository read permission is needed.

```r
# install.packages("remotes")
remotes::install_github("hmutanqilong/DANDELIONdev2")
library(DANDELIONdev2)
```

Mediation uses Rcpp and qvalue. Install qvalue with Bioconductor if needed.
MDACT additionally requires HDMT >= 1.0.5:

```r
# install.packages("BiocManager")
BiocManager::install("qvalue")
install.packages("HDMT")
```

GBAT dependencies are optional for users who only run mediation:

```r
BiocManager::install(c("limma", "sva"))
install.packages(c("RNOmni", "SmartSVA"))
# phenix is required for trans residual quantile normalization:
# install.packages("/path/to/phenix_source.tar.gz", repos = NULL, type = "source")
```

Obtain phenix from its [original distribution](https://mathgen.stats.ox.ac.uk/genetics_software/phenix/phenix.html).
The implementation uses phenix::quantnorm; it is not replaced by a different
normalization method. msm is needed only for aiML(CALC_SE = TRUE).
Install [PLINK 1.9](https://www.cog-genomics.org/plink/1.9/) separately and
pass its executable path. Nothing is downloaded or installed automatically by
the analysis functions.

## Stage 1: GBAT

Inputs:

- Normalized expression: numeric **samples x genes**, with unique sample and gene IDs.
- Raw counts: **genes x samples**, explicitly select normalize = TRUE.
- Covariates: numeric samples x covariates with sample IDs; reordered by ID.
- Genotypes: chromosome-specific BED/BIM/FAM files, with unique IID values.
  Leading zeros in FID/IID are preserved.
- Gene annotation: gene ID column, Chromosome (or chr), genomic start/end,
  and an explicit tss column or strand (+/-). Negative-strand TSS is end.
  Raw counts additionally require positive exon length.
- Expression, covariates and genotype samples must match. The optional keep
  file uses both FID and IID. Genotype coordinates must use the same assembly
  as annotation; declared genome_build/genotype_build conflicts are rejected.
  No coordinate conversion or automatic gene-ID conversion is performed.

```r
gbat_result <- run_gbat(
  expr = expr,
  gene_info = gene_info,
  covariates = covariates,
  genotype_dir = "genotypes",
  output_dir = "results/gbat",
  gene_col = "gene_id",
  bfile_pattern = "chr{chr}_QCed",
  plink_path = "/path/to/plink",
  num_sv = 20,
  cis_window = 1e5,
  chromosomes = 1:22,
  genome_build = "hg38",
  genotype_build = "hg38"
)
```

run_gbat returns complete per-chromosome P-value matrices, h2g, Pearson R,
BLUPs, gene information, diagnostics and parameters. It also saves
gbat_result.rds and per-chromosome tables. Use a new output directory for a
new analysis; prior SVA/results are never silently reused.

Prediction failures produce NA values and diagnostic warnings, not a fabricated
heritability of 0.05. PLINK execution or configuration failures stop the run.
If SVA explicitly estimates zero latent factors, this is reported and represented
by a zero-column matrix; it is distinct from an SVA computation error.
Set num_sv = 0 only when intentionally disabling SVA.

## Format conversion

```r
input <- as_dandelion_input(gbat_result)
# Or import a saved result:
input <- as_dandelion_input("results/gbat")
```

For legacy GBAT text output, supply gene_info and gene_id_col; the directory
must contain cor_chr*.txt matrices, chr*_h2g.txt and pearsonR_chr*.txt.
A named list of full matrices can also be supplied with explicit h2g and
pearson_r tables.

The converter aligns target rows by gene ID and retains predictors with
finite h2g between zero and one and Pearson R > 0.1. Its audit table records
retention/exclusion reasons and fit_status. Explicit nonconvergence is excluded.
Legacy files without a convergence flag are marked not_reported: their numeric
QC can be checked, but an upstream fixed-heritability fallback cannot be
identified retrospectively. Rerun stage 1 when confirmed convergence is required.
The converter retains all tested target P values, including
nonsignificant values; missing tests remain NA. Significant-pair tables alone
cannot be used as mediation input.

## Stage 2: mediation

```r
fit <- dandelion(
  p_trans = input$p_trans,
  p_burden = burden,
  gene_info = input$gene_info,
  gene_id_col = input$gene_id_col,
  periph_candidates = input$periph_candidates,
  periph_mode = "GENE",
  burden_gene_col = "gene_id",
  burden_p_col = "p_value",
  method = "DACT",
  target_fdr = 0.1,
  dist = 5e6
)

annotated <- annotation_gene(
  calc_result = fit$calc_pair,
  gene_info = input$gene_info,
  gene_id_col = input$gene_id_col,
  symbol_col = input$gene_id_col
)
chains <- find_gene_chain(annotated, table = "pairs_annotated")
```

A named numeric burden vector can be used instead of a data frame.
Change method to "MDACT" to use the existing HDMT-based calibration.
Mediation FDR remains per peripheral candidate. The GBAT prediction window
(cis_window = 100 kb) and mediation cis-exclusion distance (dist = 5 Mb)
have different purposes and remain separate.

For more control, use med_gene() then calc_pair(). Existing SNP-mode
analysis, update_fdr(), annotation_snp() and built-in hg19/hg38 annotations
are retained. If input$periph_candidates is empty, inspect input$audit;
there is no eligible predictor to pass to mediation.

## Standalone GBAT discovery

compute_svs(), run_cvblup(), compute_pearson_r() and compute_trans_pvals()
remain available for stage-by-stage workflows. aggregate_pvals(),
compute_qvals() and get_sig_genes() support standalone GBAT discovery.
GBAT interchromosomal FDR is separate from DANDELION mediation FDR and does
not prefilter mediation input. The upstream standalone significant-pair
distance defaults to 10 Mb; mediation keeps its own 5 Mb default.

## Provenance and validation

- DANDELION R implementation: Peixin Tian; [original repository](https://github.com/mxxptian/DANDELION).
- DANDELIONdev refactor and integration: Qilong Tan, Liu Lab, University of Chicago.
- GBAT R implementation: Jinghui Li; [gbatR](https://github.com/liangend/gbatR),
  incorporated from the [user fork](https://github.com/hmutanqilong/gbatR)
  at a7411d8a5fc1cb2a611446e33eaa37fee6f698f6.
- GBAT method: Liu et al. (2020), [Genome Biology](https://doi.org/10.1186/s13059-020-02120-1).
- License: GPL-3; see LICENSE and inst/COPYRIGHTS.

The integrated successful numerical paths are compared against the pinned GBAT
implementation. Public synthetic genotype/expression fixtures are in
inst/extdata/gbat. Burden values used for the end-to-end demonstration are
simulated and are not biological evidence. Reproducible validation code and
results are described in [validation/GBAT_validation_report.md](validation/GBAT_validation_report.md).

A complete executable public-fixture example is installed at
system.file("examples", "gbat_pipeline.R", package = "DANDELIONdev2").
Run it with Rscript, passing a PLINK executable and a new output directory.
