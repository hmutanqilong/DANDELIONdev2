# DANDELIONdev2 GBAT Integration Implementation Plan

> **For agentic workers:** Use superpowers:executing-plans to implement this approved plan task-by-task.

**Goal:** Make GBAT stage 1 and mediation stage 2 of one independently installable R package.
**Architecture:** Preserve DANDELION's mediation implementation. Adapt pinned GBAT modules to a common coordinate/input contract, return complete trans results, and provide a separate format converter.
**Tech Stack:** R >= 4.4.1, Rcpp, PLINK 1.9, existing GBAT statistical dependencies, testthat.
**Spec:** ../specs/2026-11-02-gbat-integration.md

## Global Constraints
- Original DANDELIONdev and gbatR fork are read-only sources; all changes stay in DANDELIONdev2.
- No dandelion_gbat wrapper; run_gbat -> as_dandelion_input -> dandelion.
- Preserve DACT/MDACT algorithms, default DACT, target_fdr=0.1, dist=5e6.
- Preserve GBAT cis_window=1e5, Pearson R>0.1 and valid fitted h2 in [0,1].
- Full tested P values, not significant-only inputs; failed/untested values are NA.
- GPL-3, source attribution, private new repository; no real data in Git.
- Stage-specific optional GBAT dependencies; use tidyverse %>% for new tabular transformations.

## Review Focus
- ID order and PLINK FID/IID identity: explicit match against actual PED records.
- Negative-strand TSS versus interval start: separate tss column or strand derivation.
- Reused output directories and failed PLINK: fresh temp paths and checked exit status.
- Missing predictors/empty results: typed matrices and diagnostics, no manufactured P values.
- Statistical comparability: successful GBAT paths match upstream; mediation algorithms unchanged.

## Task 1: independent package identity
Files: DESCRIPTION, R/RcppExports.R, src/RcppExports.cpp, namespace references, tests.
- [x] Rename runtime package references, regenerate Rcpp exports and roxygen docs.
- [x] Add first-stage dependencies to Suggests and Jinghui attribution.
- [x] Build/install into .validation/library and run all inherited tests.
- [x] Compare old/new DACT and MDACT outputs in SNP and GENE modes; commit.

## Task 2: GBAT boundaries and stage 1
Files: R/gbat*.R, tests/testthat/test-gbat.R.
Interfaces: run_gbat retains upstream parameter names; gene_info uses Chromosome/start/end plus gene_col and tss (or strand).
Returns: expr, gene_info, svs, blup_results, p_trans (named chromosome list), h2g, pearson_r, diagnostics, parameters.
- [x] Add failing tests for alignment, TSS, empty dimensions, fitting failures and format-independent gene IDs.
- [x] Import pinned GBAT modules, retain normal statistical operations; add input contracts and checked PLINK invocation.
- [x] Remove h2 fallback, silent exceptions and stale SVA reuse; report per-gene failures explicitly.
- [x] Return complete matrices and QC and write reproducible results; run tests and commit.

## Task 3: format conversion
Files: R/gbat_input.R, tests/testthat/test-gbat-input.R.
Interface: as_dandelion_input(x, gene_info=NULL, gene_id_col=NULL, h2g=NULL, pearson_r=NULL).
x is a run_gbat result, named list of per-chromosome matrices, or output directory.
Returns p_trans, gene_info, gene_id_col, periph_candidates, periph_mode="GENE", audit.
- [x] Test matrix orientation/reordering, QC filtering, missing QC, duplicate IDs, invalid P, all-NA and zero-column cases.
- [x] Align by IDs, preserve NA and complete target universe, verify shared genome build when declared.
- [x] Demonstrate explicit dandelion call with separate burden input; run tests and commit.

## Task 4: integration evidence and release
Files: validation/run_gbat_validation.R, README.md, .github/workflows/R-CMD-check.yaml.
- [x] Run real upstream example PLINK/SVA/BLUP/trans with simulated burden; compare successful paths to pinned upstream.
- [x] Exercise synthetic full-universe DACT/MDACT and inherited regression data; no required discoveries on toy data.
- [x] Check Windows install, PSOCK and R CMD check; add Linux core test CI.
- [x] Fresh whole-branch review, resolve important findings with regression tests.
- [x] Verify original source hashes/status unchanged and commit the verified implementation.
- [x] Create the private GitHub repository and push the approved files after explicit user approval on 2026-11-03.
- [x] Verify Linux core CI: run 41653363617 passed on 2026-11-03 (0 errors, 0 warnings, 0 notes).
