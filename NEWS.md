# DANDELIONdev2 0.2.0

- Integrate Jinghui Li's GBAT implementation as DANDELION stage 1.
- Retain stage 2 DACT/MDACT, SNP/GENE, annotation and gene-chain APIs.
- Return complete GBAT trans matrices, QC and diagnostics from run_gbat.
- Add as_dandelion_input for separate ID alignment and format conversion.
- Add explicit TSS handling, sample identity checks, checked PLINK execution,
  and explicit fit failures instead of a fixed heritability fallback.
- Keep GBAT dependencies optional for mediation-only use.
- Add public GBAT fixtures, upstream numerical comparisons and regression tests.
## Inherited development notes

- Disable unused local FDR estimation in DACT, MDACT, and update_fdr(), including
  pi0 = 1 retries. Successful q-value calculations are unchanged; local-FDR-only
  failures no longer trigger fallback or discard exposures.

- Exclude target genes that fully cover the cis window in both GENE and SNP
  modes, matching upstream DANDELION. This shared filter applies to DACT and MDACT.

- In default DACT, skip exposures with missing or nonpositive total null weight
  before normalizing weights, matching upstream DANDELION.

- In default DACT, skip exposures with fewer than two valid distal target pairs
  after cis exclusion and finite-pair filtering, before estimating null proportions.

- In default DACT, replace exact P = 0 with .Machine$double.xmin and P = 1
  with 1 - 1e-15 in both trans and burden inputs, for GENE and SNP modes.
  This prevents nonfinite normal quantiles and changes results for exposures
  containing endpoint P-values; MDACT calculations are unchanged.

# DANDELIONdev2 0.1.4

- Merge nearby peripheral gene intervals transitively with an inclusive loci_window gap.
- Preserve region fields and sorted pipe-separated labels for both annotation modes.
- Re-annotate saved results to update regions; statistical calculations are unchanged.

# DANDELIONdev2 0.1.3

- Add opt-in MDACT with HDMT proportion estimation and per-exposure qvalue.
- Keep default DACT output unchanged; MDACT pair tables add DANDELION_qvalue.
- Add update_fdr() to reuse complete results when changing the FDR threshold.
- Preserve the selected R library in PSOCK workers for consistent package loading.


# DANDELIONdev2 0.1.2

  ### Updates

  - Refined runtime `[INFO]` reporting and preflight messaging
  - Added stable empty-result handling across `dandelion()`, `annotation()`, and `find_gene_chain()`
  - Removed legacy argument aliases from the public API
  - Expanded package documentation, help pages, and README to match the current workflow
  - Improved installation and testing readiness for broader external use

# DANDELIONdev2 0.1.0

### Major refactor highlights

- Reorganized the analysis workflow into explicit stages: `med_gene()`, `calc_pair()`, `annotation()`, and `find_gene_chain()`.
- Changed the default `med_gene()` behavior to apply shared finite filtering while preserving alignment across mediator and burden vectors.
- Standardized public argument names across the package, including `gene_info`, `gene_id_col`, `snp_info`, and `cis_gene_anno`, and removed legacy compatibility aliases from the public API.
- Added explicit SNP-mode and GENE-mode annotation layers with deterministic cis-gene handling and nearest-TSS fallback for unresolved SNPs.
- Moved loci collapsing into annotation-stage post-processing with configurable `loci_window` logging.
- Added `find_gene_chain()` to summarize multi-step `periph_anno -> med_gene` chains.
- Added centralized parallel backend resolution and progress reporting for mediation scans.
- Added preflight overlap checks in `med_gene()` to catch empty critical intersections before running DACT.
- Refined runtime `[INFO]` output and preflight reporting to distinguish non-error status messages from warnings.
- Added stable empty-result handling across `dandelion()`, `annotation()`, and `find_gene_chain()`.
- Converted the refactor into a tested R package with built-in datasets, `data-raw` generation scripts, roxygen documentation, and `R CMD check` validation.

### Data resources

- Built-in package datasets now include `gene_position_hg19` and `gene_position_hg38`.
- GENCODE v48 comparison datasets are stored in `data-raw/output/` for repository use only and are not shipped as built-in package data.
