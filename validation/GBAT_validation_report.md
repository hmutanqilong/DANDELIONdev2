# DANDELIONdev2 0.2.0 integration validation

Validated on 2026-11-02. Implementation under test: Git commit e1da47e.
Subsequent report-only commits do not change package code.

## Scope and result

GBAT is stage 1 of the independently installable DANDELIONdev2 package.
The public workflow is run_gbat() -> as_dandelion_input() -> dandelion().
No dandelion_gbat() wrapper is introduced. Original DANDELIONdev source
files and working-tree status were checked against the saved baseline and
remain unchanged. The gbatR fork is used as a read-only source.

The GBAT reference is hmutanqilong/gbatR at
a7411d8a5fc1cb2a611446e33eaa37fee6f698f6, originally implemented by Jinghui Li.
Successful numerical paths are preserved; failed fits no longer receive a
manufactured heritability value.

## Windows package verification

Environment: Windows 11 x64, R 4.4.1, Rtools44, PLINK 1.9.0 (27 Sep 2026).

- Source build and installation succeeded; DANDELIONdev and DANDELIONdev2
  load together using separate namespaces.
- Final R CMD check --no-manual --no-vignettes: **0 errors, 0 warnings,
  2 notes**.
- Testthat: **315 passes, 0 failures, 0 warnings, 1 skip**. The skipped test
  concerns data-raw scripts, which are excluded from the built source package.
- Notes: optional suggested package pbmcapply was unavailable on Windows;
  installed package size was 5.8 MB (including 4.1 MB of inherited annotation data).
- The PLINK failure-path test ran with an actual PLINK executable. Stage-specific
  heavy GBAT dependencies were available for the public example.

Local evidence (ignored by Git): .validation/final-check.log,
.validation/check/DANDELIONdev2.Rcheck/00check.log, and
.validation/check/DANDELIONdev2.Rcheck/tests/testthat.Rout.

## Public GBAT end-to-end comparison

Public upstream fixtures contain 300 samples, 50 genes and five chromosomes.

- All 50 BLUP fits and trans-association paths completed.
- All 50 BLUP outputs and all 2,500 trans P values agreed with the pinned
  reference at tolerance 1e-12.
- All 50 retained predictors had confirmed convergence.
- In-memory and saved-result format conversion agreed.
- The initial SVA calculation estimated zero effective factors despite three
  requested factors. The integrated code explicitly warns and records zero
  effective factors instead of rejecting the upstream zero-factor result.
- With simulated burden values, DACT produced 10 pairs and MDACT produced
  5 pairs. **MDACT calibration failed for 15 of 50 exposures on this small
  toy target universe**, and those failures were explicitly reported.
- The DACT output completed gene annotation and gene-chain extraction,
  yielding seven collapsed peripheral loci.

These are integration checks, not biological discoveries or evidence that
every toy MDACT calibration succeeds. Full target universes are retained;
GBAT significance filtering is not applied before mediation.

Local evidence: .validation/gbat-example.log,
.validation/full-trans-comparison.log, .validation/downstream.log,
.validation/gbat-example/, and .validation/gbat-reference/.

## Mediation regression

Existing locally prepared inputs were read without modification. Three
peripheral candidates were selected per mode while retaining every target.

| Mode | Method | Targets | Predictors | Pairs | Old/new comparison |
| --- | --- | ---: | ---: | ---: | --- |
| GENE | DACT | 13,522 | 3 | 2 | Equal at 1e-12 |
| GENE | MDACT | 13,522 | 3 | 1 | Equal at 1e-12 |
| SNP | DACT | 15,057 | 3 | 2 | Equal at 1e-12 |
| SNP | MDACT | 15,057 | 3 | 2 | Equal at 1e-12 |

Only timestamps were removed before comparing result objects. Two-worker
PSOCK MDACT results also agreed with serial results in both modes.
The parsed mediation implementations in main_function.R, helper_function.R,
mdact.R, pipeline_function.R and update_fdr.R are identical after substituting
the package name.

This is a representative regression subset, not a new full-cohort analysis
or a rerun of every peripheral candidate. Real inputs and generated results
remain outside Git.

Local evidence: .validation/mediation-regression.log and
.validation/mediation-regression.tsv.

## Boundary checks and independent review

Tests cover sample/gene ID alignment, explicit or strand-derived TSS,
FID/IID matching, failed PLINK execution, nonconvergence, all-NA/empty matrices,
complete target retention, missing QC, invalid P values and duplicate IDs.

An independent whole-change review identified two important importer issues.
Both were reproduced with failing tests and fixed before the final package check:

1. Legacy text files preserve leading-zero IDs, numeric all-NA columns and
   zero-column matrices.
2. Explicit false or missing-valued convergence flags exclude predictors;
   flags absent from legacy files are recorded as fit_status = "not_reported".

Legacy files without convergence metadata remain importable. Historical
fixed-h2 fallback values cannot be distinguished from legitimate estimates
using those files alone. Rerun stage 1 when confirmed convergence is required.

## Reproduction

Install the package and its documented GBAT dependencies, then run the
installed public example with PLINK and a fresh output directory:

    example_script <- system.file("examples", "gbat_pipeline.R", package = "DANDELIONdev2")
    system2(file.path(R.home("bin"), "Rscript"), c(shQuote(example_script),
      shQuote("/path/to/plink"), shQuote("/path/to/new-output")))

For the pinned upstream comparison, clone the fork into
.validation/gbat-upstream, check out the recorded commit, place PLINK at
.validation/tools/plink/plink.exe, and run
Rscript validation/run_gbat_validation.R from the repository root.
A fresh timestamped output directory is created unless a path is supplied.

validation/run_integration_regression.R additionally requires the original
DANDELIONdev package and locally prepared regression inputs; those inputs are
intentionally not distributed.

The Linux workflow in .github/workflows/R-CMD-check.yaml checks core
installation and tests on GitHub Actions. It does not install PLINK or the
full optional GBAT dependency set; the full GBAT numerical comparison above
was performed locally on Windows. Remote workflow status is recorded at release.
## Publication status

Local implementation, source archive, Windows checks and review are complete.
Following explicit user approval on 2026-11-03, the private repository
[hmutanqilong/DANDELIONdev2](https://github.com/hmutanqilong/DANDELIONdev2)
was created and the verified main branch was pushed.
The payload contains tracked package source, documentation, tests and public
synthetic fixtures; ignored local validation outputs and real inputs are excluded.
Repository visibility was independently verified as private through the GitHub API.
Linux core CI passed on 2026-11-03 for implementation commit
ba09e5092c4ffc4cdcdee58f6dd00d81f99eaf01:
[GitHub Actions run 41653363617](https://github.com/hmutanqilong/DANDELIONdev2/actions/runs/41653363617).
R CMD check on Ubuntu 26.04.1 / R 4.6.2 reported
**0 errors, 0 warnings, 0 notes**. Installation and core tests passed.
PLINK and optional GBAT dependencies were not installed in this core workflow;
the full GBAT numerical validation remains the Windows run documented above.
The subsequent publication-status commit only changes excluded documentation.

Checked source archive: .validation/artifacts/DANDELIONdev2_0.2.0.tar.gz.
SHA-256: 62150F563923232213052CE7D20E568A4DC1B67747808C41378CE51005F4B06F.