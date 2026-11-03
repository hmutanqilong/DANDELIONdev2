# SNP real-data validation

This complements the completed GENE validation. The primary SNP threshold is
FDR 0.05, matching the user's Ribs eQTLGen/eBMD workflow. FDR 0.01 is used only
to test tightening and restoring the threshold.

Inputs remain in test_datasets_and_code/snp_level. Derived files and logs are
under .validation/results/snp_level and .validation/snp-*.log.

## Scope and baseline

The supplied original result covers Ribs; validation uses that site. The other
burden columns are not additional validation runs. Preparation uses the original
GWAS threshold 5e-5, burden threshold 2.7e-6, burden-gene flanks 100 kb, the bundled
hg19 reference, the supplied cis-gene map, and analysis distance 5 Mb. It selects
1,553 candidate SNPs from a trans matrix with 15,057 gene columns before transpose.

The only full original SNP result supplied is the annotated 28-row TSV.
The new default DACT is recomputed for all 1,553 SNPs and compared with every
column and row of that TSV. A separate three-SNP run (two original discoveries,
one SNP absent from the discovery table) compares complete old/new package
results, including all tested P values. There is no claim of a full old-package
SNP recomputation or full original SNP matrix comparison.

The full default DACT run uses 16 external validation workers and batches of 20
SNPs to limit worker memory. Each SNP retains its complete target-gene test
universe; matrices are restored to the original candidate order. MDACT at 0.05 uses eight external workers with the same batching scheme. The independent 0.01 run calls dandelion() directly with four PSOCK workers and chunk_size = 1553. Complete-result agreement validates the batching.

## Reproduce

Run from the repository root, with the local libraries described in README.md.
Do not edit the runner while a phase is executing.

~~~powershell
& 'D:/R-4.4.1/bin/Rscript.exe' --vanilla validation/run_snp_validation.R prepare
& 'D:/R-4.4.1/bin/Rscript.exe' --vanilla validation/run_snp_validation.R baseline
& 'D:/R-4.4.1/bin/Rscript.exe' --vanilla validation/run_snp_validation.R dact_smoke
& 'D:/R-4.4.1/bin/Rscript.exe' --vanilla validation/run_snp_validation.R dact
& 'D:/R-4.4.1/bin/Rscript.exe' --vanilla validation/run_snp_validation.R mdact
& 'D:/R-4.4.1/bin/Rscript.exe' --vanilla validation/run_snp_validation.R mdact001
& 'D:/R-4.4.1/bin/Rscript.exe' --vanilla validation/run_snp_validation.R compare
~~~

The baseline phase loads unmodified 0.1.2 from .validation/baseline-library;
all other fitting phases use 0.1.3 from .validation/final-library. Dependencies
are in .validation/library. The system installation is not changed.

The comparison reads saved RDS files, checks complete 0.05 -> 0.01 results against
an independent MDACT fit at 0.01, verifies SNP annotations and regions, then
checks restoration to 0.05. Common gene_pairs output gains only
DANDELION_qvalue. Extra trans-P evidence is written to a separate diagnostic TSV.

## Reuse a complete MDACT result

~~~r
library(DANDELIONdev2)
fit <- readRDS(".validation/results/snp_level/mdact_result.rds")
fit_001 <- update_fdr(fit, target_fdr = 0.01)
anno_001 <- annotation_snp(fit_001$calc_pair,
  cis_gene_anno = cis_gene_anno, snp_info = snp_info,
  gene_info = gene_position_hg19, gene_id_col = "gene_name")
gene_pairs_001 <- anno_001$gene_pair_annotated
~~~

Use the same reference and cis annotation as the initial fit. Keep the complete
fit RDS so that relaxing a threshold can restore pairs absent from gene_pairs.
