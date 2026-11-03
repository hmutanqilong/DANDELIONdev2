# Integration provenance

DANDELIONdev2 0.2.0 is an independent derivative of local DANDELIONdev 0.1.4.
The original source directory and remote repository were not modified.

GBAT implementation: Jinghui Li, GPL-3.
Source fork: https://github.com/hmutanqilong/gbatR
Source revision: a7411d8a5fc1cb2a611446e33eaa37fee6f698f6
Public fixtures: inst/extdata/gbat, copied from the same revision.

The baseline snapshot commit in this new repository is f4bca18.
It includes the original local uncommitted test additions:
test-cis-window.R, test-dact-boundaries.R, test-qvalue-path.R and the modified
test-mdact.R, plus three existing asthma validation scripts.
All five mediation implementation modules retain expression-identical code
after substitution of the new package name. Only new GBAT stages and format
conversion introduce new analysis behavior.

Integration corrections include explicit TSS, FID/IID alignment, checked PLINK
execution, no stale output reuse, no invented heritability on fit failure,
complete returned matrices and explicit QC/diagnostics. Standalone GBAT cutoffs
include equality and zero P values; invalid P values error. Successful BLUP and
seeded trans P values are checked against the fixed upstream implementation.Original DANDELIONdev commit: 576672c7905e3706cfc57e10c73503cb1e2122fb
