#' Compute standalone GBAT FDR thresholds
#' @param pval_list List of interchromosomal P-value vectors from [aggregate_pvals()].
#' @param fdr_levels FDR thresholds in (0,1).
#' @return Named P-value cutoffs; NA means no discoveries at that threshold.
#' @export
compute_qvals <- function(pval_list, fdr_levels = c(0.05, 0.1)) {
  values <- unlist(pval_list, use.names = FALSE)
  if (!is.numeric(values) || any(is.infinite(values)) ||
      any(values < 0 | values > 1, na.rm = TRUE)) stop("P-values must be in [0,1] or NA.")
  if (!is.numeric(fdr_levels) || !length(fdr_levels) ||
      any(!is.finite(fdr_levels) | fdr_levels <= 0 | fdr_levels >= 1)) stop("Invalid FDR levels.")
  values <- values[!is.na(values)]
  if (!length(values)) stop("No valid interchromosomal P-values.")
  q <- qvalue::qvalue(values)
  cutoffs <- vapply(fdr_levels, function(fdr) {
    passing <- q$qvalues <= fdr
    if (!any(passing)) return(NA_real_)
    max(q$pvalues[passing])
  }, numeric(1))
  names(cutoffs) <- paste0("fdr", fdr_levels)
  cutoffs
}
