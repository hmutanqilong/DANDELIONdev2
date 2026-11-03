#' Assess cis-genetic prediction quality
#' @param blup_matrix Named samples-by-predictors matrix.
#' @param expr Named samples-by-genes expression matrix.
#' @return A data frame with gene and pearsonR; failed predictions have NA.
#' @export
compute_pearson_r <- function(blup_matrix, expr) {
  expr <- .gbat_matrix(expr, "expr")
  blup_matrix <- .gbat_matrix(blup_matrix, "blup_matrix", allow_na = TRUE)
  if (!setequal(rownames(expr), rownames(blup_matrix))) stop("BLUP and expression sample IDs must match.")
  if (length(setdiff(colnames(blup_matrix), colnames(expr)))) stop("BLUP predictor genes are missing from expression.")
  blup_matrix <- blup_matrix[match(rownames(expr), rownames(blup_matrix)), , drop = FALSE]
  pr <- vapply(seq_len(ncol(blup_matrix)), function(i) {
    g <- blup_matrix[, i]
    e <- expr[, colnames(blup_matrix)[i]]
    if (anyNA(g) || stats::sd(g) == 0 || stats::sd(e) == 0) return(NA_real_)
    stats::cor(g, e)
  }, numeric(1))
  data.frame(gene = as.character(colnames(blup_matrix)), pearsonR = pr)
}
