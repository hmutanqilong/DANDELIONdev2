#' Normalize raw counts for GBAT
#'
#' Retains the upstream RPKM-like scaling, sample quantile normalization and
#' per-gene inverse-normal transform. Gene lengths must be positive exon lengths.
#' @param count_matrix Numeric nonnegative counts, genes by samples.
#' @param gene_info Gene coordinates and a positive length column.
#' @param min_cpm Minimum counts per million.
#' @param min_sample_frac Required sample fraction.
#' @param gene_col Gene ID column in gene_info.
#' @return A list with expr (samples by genes) and aligned gene_info.
#' @export
normalize_counts <- function(count_matrix, gene_info, min_cpm = 0.5, min_sample_frac = 0.5, gene_col = "gene") {
  .gbat_require(c("limma", "RNOmni"))
  count_matrix <- .gbat_matrix(count_matrix, "count_matrix")
  if (any(count_matrix < 0)) stop("Counts must be nonnegative.")
  if (length(min_cpm) != 1 || !is.finite(min_cpm) || min_cpm < 0 ||
      length(min_sample_frac) != 1 || !is.finite(min_sample_frac) ||
      min_sample_frac <= 0 || min_sample_frac > 1) stop("Invalid count filtering thresholds.")
  info <- .gbat_gene_info(gene_info, gene_col)
  common <- intersect(rownames(count_matrix), info[[gene_col]])
  if (!length(common)) stop("No count genes match gene_info.")
  info <- info[match(common, info[[gene_col]]), , drop = FALSE]
  keep <- !info$Chromosome %in% c("chrX", "chrY", "chrM", "chrMT")
  info <- info[keep, , drop = FALSE]
  counts <- count_matrix[common[keep], , drop = FALSE]
  if (!"length" %in% names(info) || !is.numeric(info$length) ||
      any(!is.finite(info$length) | info$length <= 0)) stop("gene_info requires positive exon length values.")
  totals <- colSums(counts)
  if (!nrow(counts) || any(totals <= 0)) stop("No usable autosomal counts or zero library size.")
  cpm <- sweep(counts, 2, totals / 1e6, "/")
  keep <- rowSums(cpm >= min_cpm) >= ncol(counts) * min_sample_frac
  counts <- counts[keep, , drop = FALSE]
  info <- info[keep, , drop = FALSE]
  if (!nrow(counts)) stop("No genes pass count filtering.")
  rpk <- sweep(counts, 1, info$length, "/")
  totals <- colSums(rpk)
  if (any(totals <= 0)) stop("Zero library size after filtering.")
  rpkm <- sweep(rpk, 2, totals / 1e6, "/")
  # With one gene, quantile normalization is simply the common mean.
  qn <- if (nrow(rpkm) == 1L) matrix(mean(rpkm), 1, ncol(rpkm)) else limma::normalizeQuantiles(rpkm)
  expr <- matrix(vapply(seq_len(nrow(qn)), function(i) RNOmni::RankNorm(qn[i, ]),
                        numeric(ncol(qn))), nrow = ncol(qn), ncol = nrow(qn))
  dimnames(expr) <- list(colnames(counts), info[[gene_col]])
  list(expr = expr, gene_info = info)
}
