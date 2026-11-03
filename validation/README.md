# GENE validation

Run from the DANDELIONdev2 repository root. Input files remain in
test_datasets_and_code/gene_level; outputs go to .validation/results/gene_level.

The runner uses the 1,295 exposures saved in the supplied original result.
It applies the provided hg38 annotation filters and parameters:
T1D, M1.001, CD4stim8hr, distance 5e6, burden threshold 2.7e-6.
The primary DACT/MDACT comparison is at FDR 0.1. The 0.05 run checks rethresholding.

## Local libraries

- .validation/baseline-library: unmodified e98eb71 (0.1.2).
- .validation/library: isolated dependencies and initial development installation.
- .validation/final-library: final 0.1.3 installation.
- System-installed packages were not replaced.

The completed baseline comparison uses the supplied original RDS/TSV. The new DACT run recomputes all exposures in 20 external validation workers, without changing per-exposure statistics. The optional baseline phase reruns the old package serially and is not needed for this comparison.

## Reproduce

~~~powershell
& 'D:/R-4.4.1/bin/Rscript.exe' --vanilla validation/run_gene_validation.R prepare
& 'D:/R-4.4.1/bin/Rscript.exe' --vanilla validation/run_gene_validation.R dact
& 'D:/R-4.4.1/bin/Rscript.exe' --vanilla validation/run_gene_validation.R mdact
& 'D:/R-4.4.1/bin/Rscript.exe' --vanilla validation/run_gene_validation.R mdact005
& 'D:/R-4.4.1/bin/Rscript.exe' --vanilla validation/run_gene_validation.R compare
~~~

GENE preparation freezes candidates from the original result so candidate mapping
does not confound comparison. The supplied run scripts and input files are unchanged.
The SNP real-data follow-up is complete at FDR 0.05; see SNP_README.md and SNP_validation_report.md. Synthetic tests also exercise both mode paths.

## Use the local result without rerunning MDACT

~~~r
.libPaths(c(
  "F:/Tql/Project/Core_Gene_Investigation/DANDELIONdev2/.validation/final-library",
  "F:/Tql/Project/Core_Gene_Investigation/DANDELIONdev2/.validation/library",
  .libPaths()
))
library(DANDELIONdev2)

fit <- readRDS(".validation/results/gene_level/mdact_result.rds")
fit_005 <- update_fdr(fit, target_fdr = 0.05)
anno_005 <- annotation_gene(fit_005$calc_pair, gene_info = gencode,
                           gene_id_col = "gene_id", symbol_col = "gene_name")
gene_pairs_005 <- anno_005$gene_pair_annotated
~~~

Use the same filtered gencode table as the initial analysis. The statistical score
is stored in DANDELION_pval; selection uses DANDELION_qvalue. The complete fit
preserves all tested q-values, including currently nonsignificant pairs.
## SNP follow-up

The SNP primary threshold is FDR 0.05. See [SNP reproduction](SNP_README.md)
and [SNP validation report](SNP_validation_report.md) for the completed Ribs comparison.

## Region update (0.1.4)

The region merge rule now uses inclusive interval gaps and transitive merging; dev labels and statistical results are unchanged. See [region validation](REGION_validation_report.md). Re-annotated real results are saved separately under .validation/results/region_v014. Historical statistical validation above uses 0.1.3.
