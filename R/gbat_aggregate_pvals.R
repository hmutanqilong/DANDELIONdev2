#' Aggregate GBAT interchromosomal P values
#' @param cor_results_list List of target-by-predictor P-value matrices.
#' @param h2g_results_list Matching list of heritability data frames.
#' @param gene_pos Gene intervals.
#' @param chr Predictor chromosome identifier, retained for the GBAT interface.
#' @param gene_col Gene identifier column.
#' @return Finite interchromosomal P values for predictors with valid h2g.
#' @export
aggregate_pvals <- function(cor_results_list, h2g_results_list, gene_pos, chr, gene_col = "gene") {
  info <- .gbat_gene_info(gene_pos, gene_col)
  if (length(cor_results_list) != length(h2g_results_list)) stop("P-value and h2g lists must align.")
  output <- list()
  for (i in seq_along(cor_results_list)) {
    p <- .gbat_matrix(cor_results_list[[i]], "P-values", allow_na = TRUE)
    h2 <- h2g_results_list[[i]]
    if (!all(c(gene_col, "h2g") %in% names(h2))) stop("Missing h2g columns.")
    .gbat_ids(as.character(h2[[gene_col]]), "h2g QC")
    for (gene in colnames(p)) {
      value <- h2$h2g[match(gene, h2[[gene_col]])]
      if (!is.finite(value) || value < 0 || value > 1) next
      target_chr <- info$chr[match(rownames(p), info[[gene_col]])]
      source_chr <- info$chr[match(gene, info[[gene_col]])]
      if (anyNA(target_chr) || is.na(source_chr)) stop("Missing gene coordinates.")
      values <- p[target_chr != source_chr, gene]
      if (any(values < 0 | values > 1, na.rm = TRUE)) stop("P-values must be within [0,1].")
      output[[length(output) + 1L]] <- values[is.finite(values)]
    }
  }
  as.numeric(unlist(output, use.names = FALSE))
}
