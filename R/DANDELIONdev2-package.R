#' DANDELIONdev2: integrated genetic trans-association and mediation
#'
#' Stage 1 uses Jinghui Li's GBAT implementation to estimate cis-genetic
#' expression and complete trans associations: [run_gbat()].
#' [as_dandelion_input()] converts these results into stage 2 inputs without
#' filtering by trans or burden significance.
#'
#' Stage 2 combines trans P values with gene-level burden evidence:
#' [med_gene()] then [calc_pair()], or the existing [dandelion()] convenience
#' function. DACT and MDACT and both SNP/GENE modes remain supported.
#' [annotation()] and [find_gene_chain()] provide downstream interpretation.
#'
#' Gene annotation datasets for hg19 and hg38 and toy mediation datasets are
#' included. Public GBAT genotype/expression fixtures are in extdata/gbat.
#' GBAT dependencies are required only when running their corresponding stages.
#'
#' @seealso [run_gbat()], [as_dandelion_input()], [dandelion()], [med_gene()],
#'   [calc_pair()], [annotation()], [find_gene_chain()], [update_fdr()]
#' @name DANDELIONdev2-package
"_PACKAGE"

#' @useDynLib DANDELIONdev2, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom stats var as.formula setNames
NULL
