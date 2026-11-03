#' DANDELIONdev: distal-to-proximal mediation workflow for gene prioritization
#'
#' `DANDELIONdev` provides a staged workflow for identifying candidate disease
#' proximal genes from distal association signals and gene-level burden
#' statistics.
#'
#' The package is organized around four main analysis stages:
#' 1. `med_gene()` identifies significant distal-to-proximal mediation targets
#'    from a trans-association p-value matrix and burden statistics.
#' 2. `calc_pair()` converts the mediation output into pair-level summary tables
#'    for downstream annotation and interpretation.
#' 3. `annotation()` adds biological annotations in either SNP mode or GENE
#'    mode. Mode-specific helpers `annotation_snp()` and `annotation_gene()`
#'    are also available.
#' 4. `find_gene_chain()` builds directed graphs from annotated pairs and
#'    extracts multi-step gene chains.
#'
#' For convenience, `dandelion()` wraps the first two stages, `med_gene()` and
#' `calc_pair()`, into a single call. Annotation and chain extraction remain
#' explicit downstream steps.
#'
#' The package supports two analysis modes:
#' - `"SNP"` mode, where peripheral candidates are genetic variants.
#' - `"GENE"` mode, where peripheral candidates are genes.
#'
#' Built-in annotation datasets are provided for both genome builds:
#' `gene_position_hg19` and `gene_position_hg38`.
#' Built-in toy datasets are also available for quick testing and
#' documentation examples: `toy_snp_example` and `toy_gene_example`.
#'
#' A typical staged workflow is:
#' 1. Run `med_gene()`.
#' 2. Run `calc_pair()`.
#' 3. Run `annotation()`.
#' 4. Optionally run `find_gene_chain()`.
#'
#' @seealso [med_gene()], [calc_pair()], [annotation()], [annotation_snp()],
#'   [annotation_gene()], [find_gene_chain()], [dandelion()]
#' @name DANDELIONdev-package
"_PACKAGE"

#' @useDynLib DANDELIONdev, .registration = TRUE
#' @importFrom Rcpp evalCpp
NULL
