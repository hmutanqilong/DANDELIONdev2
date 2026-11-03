#' Estimate surrogate variables for GBAT
#' @param expr Normalized numeric expression matrix, samples by genes.
#' @param num_sv Number of surrogate variables; zero explicitly disables SVA.
#' @return A named samples-by-num_sv numeric matrix.
#' @export
compute_svs <- function(expr, num_sv = 20) {
  expr <- .gbat_matrix(expr, "expr")
  .gbat_num_sv(num_sv, expr)
  if (num_sv == 0) return(matrix(numeric(), nrow(expr), 0, dimnames = list(rownames(expr), character())))
  .gbat_require("sva")
  mod0 <- matrix(1, nrow(expr), 1)
  out <- sva::sva(dat = t(expr), mod = mod0, n.sv = num_sv, method = "two-step")
  if (is.null(dim(out$sv)) && length(out$sv) == nrow(expr) && all(is.finite(out$sv)) && all(out$sv == 0)) {
    warning("SVA estimated zero latent factors; returning an explicit zero-column matrix.", call. = FALSE)
    return(matrix(numeric(), nrow(expr), 0, dimnames = list(rownames(expr), character())))
  }
  svs <- as.matrix(out$sv)
  if (nrow(svs) != nrow(expr) || ncol(svs) != num_sv || any(!is.finite(svs))) stop("SVA returned invalid surrogate variables.")
  dimnames(svs) <- list(rownames(expr), paste0("SV", seq_len(ncol(svs))))
  svs
}

.make_smartsva <- function(expr, K, X) {
  mod0 <- matrix(1, nrow(expr), 1)
  mod <- cbind(mod0, X)
  out <- SmartSVA::smartsva.cpp(dat = t(expr), mod = mod, n.sv = K, mod0 = mod0)
  if (is.null(dim(out$sv)) && length(out$sv) == nrow(expr) && all(is.finite(out$sv)) && all(out$sv == 0)) {
    warning("SVA estimated zero latent factors; returning an explicit zero-column matrix.", call. = FALSE)
    return(matrix(numeric(), nrow(expr), 0, dimnames = list(rownames(expr), character())))
  }
  svs <- as.matrix(out$sv)
  if (nrow(svs) != nrow(expr) || ncol(svs) != K || any(!is.finite(svs))) stop("SmartSVA returned invalid surrogate variables.")
  svs
}
