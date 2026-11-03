#' Compute complete GBAT trans-association P values
#'
#' Retains all target rows and predictor columns. Ineligible or failed predictors
#' have NA values and an explicit diagnostics record; errors are never ignored.
#' @param expr Normalized expression matrix, samples by target genes.
#' @param blup_matrix Named samples-by-predictors matrix from [run_cvblup()].
#' @param pearson_r Data frame with gene and pearsonR; R must exceed 0.1.
#' @param num_sv Number of SmartSVA variables; zero explicitly disables SVA.
#' @return A target-by-predictor P-value matrix with a diagnostics attribute.
#' @export
compute_trans_pvals <- function(expr, blup_matrix, pearson_r, num_sv = 20) {
  expr <- .gbat_matrix(expr, "expr")
  blup_matrix <- .gbat_matrix(blup_matrix, "blup_matrix", allow_na = TRUE)
  if (!setequal(rownames(expr), rownames(blup_matrix))) stop("BLUP and expression sample IDs must match.")
  blup_matrix <- blup_matrix[match(rownames(expr), rownames(blup_matrix)), , drop = FALSE]
  .gbat_num_sv(num_sv, expr)
  if (!all(c("gene", "pearsonR") %in% names(pearson_r)) || !is.numeric(pearson_r$pearsonR)) stop("Invalid Pearson QC table.")
  .gbat_ids(as.character(pearson_r$gene), "Pearson QC")
  if (length(setdiff(colnames(blup_matrix), pearson_r$gene))) stop("Missing Pearson QC for BLUP predictors.")
  if (num_sv > 0 && ncol(blup_matrix)) .gbat_require(c("SmartSVA", "phenix"))
  p <- matrix(NA_real_, ncol(expr), ncol(blup_matrix),
              dimnames = list(colnames(expr), colnames(blup_matrix)))
  diagnostics <- vector("list", ncol(blup_matrix))
  for (i in seq_len(ncol(blup_matrix))) {
    gene <- colnames(blup_matrix)[i]
    pr <- pearson_r$pearsonR[match(gene, pearson_r$gene)]
    g <- blup_matrix[, i]
    if (!is.finite(pr) || pr <= 0.1 || any(!is.finite(g))) {
      diagnostics[[i]] <- data.frame(gene = gene, stage = "trans", status = "skipped", message = "Invalid BLUP or Pearson R <= 0.1.")
      next
    }
    fit <- tryCatch({
      sd_g <- stats::sd(g)
      if (!is.finite(sd_g) || sd_g < 1e-10) stop("BLUP variance is zero.")
      g_norm <- (g - mean(g)) / sd_g
      rQN <- expr
      if (num_sv > 0) {
        g_sva <- .make_smartsva(expr, num_sv, g)
        if (ncol(g_sva)) {
          rlm <- stats::lm(expr ~ g_sva)
          rQN <- phenix::quantnorm(as.matrix(stats::resid(rlm)))
        }
      }
      fit <- stats::lm(rQN ~ g_norm)
      summaries <- if (inherits(fit, "mlm")) summary(fit) else list(summary(fit))
      values <- vapply(summaries, function(z) z$coefficients[2, 4], numeric(1))
      values[!is.finite(values)] <- NA_real_
      if (!any(is.finite(values))) stop("No finite target P values.")
      values
    }, error = identity)
    if (inherits(fit, "error")) {
      diagnostics[[i]] <- .gbat_failure(gene, "trans", conditionMessage(fit))
    } else {
      p[, i] <- fit
      diagnostics[[i]] <- data.frame(gene = gene, stage = "trans", status = "ok", message = "")
    }
  }
  attr(p, "diagnostics") <- dplyr::bind_rows(diagnostics)
  p
}
