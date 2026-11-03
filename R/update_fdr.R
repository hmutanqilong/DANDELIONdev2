#' Refilter a complete DANDELION result at a new FDR threshold
#'
#' MDACT results reuse the full stored q-value matrix without refitting.
#' Legacy DACT results recompute q-values per exposure from the saved mat.p;
#' supply the original p_burden for rebuilding pair summaries. Input data,
#' candidate universe and statistical method must be unchanged.
#'
#' @details
#' Both tightening and relaxing the FDR threshold are supported. Save the
#' complete fit with [saveRDS()]; a filtered pair table cannot recover excluded
#' pairs. The input object is unchanged. Threshold updates do not rerun the
#' mediation score calculation or MDACT calibration. Re-run annotation on the
#' returned `calc_pair` using the original annotation inputs.
#'
#' @seealso [dandelion()], [med_gene()], [annotation_gene()], [annotation_snp()]
#' @param result The complete list returned by dandelion(), not an annotated
#'   pair table. It must contain med_result and calc_result.
#' @param target_fdr New FDR threshold, strictly between zero and one.
#' @param p_burden Original burden input, required only for legacy DACT results.
#'   MDACT uses its saved burden context and does not accept a replacement.
#' @param show_progress Logical; display progress while rebuilding summaries.
#' @param verbose Logical; print informative messages.
#' @return A new dandelion result with updated significance and pair summaries.
#'   Both convenience aliases are updated. Run annotation_gene() or
#'   annotation_snp() on its calc_pair to regenerate annotations and regions.
#' @export
update_fdr <- function(result, target_fdr, p_burden = NULL, show_progress = TRUE, verbose = TRUE) {
  if (!is.numeric(target_fdr) || length(target_fdr) != 1L || !is.finite(target_fdr) ||
      target_fdr <= 0 || target_fdr >= 1) {
    stop("target_fdr must be a single numeric value in (0,1).")
  }
  if (!is.list(result) || is.null(result$med_result) || is.null(result$calc_result)) {
    stop("result must be a complete dandelion() result, not a pair table.")
  }
  med <- result$med_result
  meta <- result$calc_result$meta
  if (!is.matrix(med$mat.p) || is.null(rownames(med$mat.p)) ||
      is.null(colnames(med$mat.p)) || !is.list(meta)) {
    stop("The complete result must contain the original named mat.p and calc_result metadata.")
  }
  is_mdact <- identical(med$method, "MDACT")
  if (is_mdact) {
    if (!is.null(p_burden)) stop("MDACT uses its saved p_burden; do not replace it when updating FDR.")
    if (is.null(med$mat.q) || is.null(result$fdr_context$p_burden)) {
      stop("MDACT result is missing the complete q-value matrix or burden context.")
    }
    .validate_mat_q(med$mat.q, med$mat.p)
    q <- med$mat.q
    p_burden <- result$fdr_context$p_burden
  } else {
    if (!is.null(med$method) && !identical(med$method, "DACT")) stop("Unknown result method.")
    if (is.null(p_burden)) stop("Supply the original p_burden when updating a legacy DACT result.")
    q <- matrix(NA_real_, nrow(med$mat.p), ncol(med$mat.p), dimnames = dimnames(med$mat.p))
    for (id in med$periph_candidate) {
      ok <- is.finite(med$mat.p[, id])
      if (!any(ok)) next
      p <- med$mat.p[ok, id]
      s <- try(qvalue::qvalue(p, lfdr.out = FALSE), silent = TRUE)
      if (inherits(s, "try-error")) s <- qvalue::qvalue(p, pi0 = 1, lfdr.out = FALSE)
      q[ok, id] <- s$qvalues
    }
  }
  med$mat.sig <- matrix(0L, nrow(q), ncol(q), dimnames = dimnames(q))
  med$mat.sig[which(is.finite(q) & q <= target_fdr)] <- 1L
  if (length(med$periph_candidate) == 0L) {
    calc <- .make_empty_calc_result(periph_mode = meta$periph_mode,
      burden_threshold = meta$burden_threshold, burden_gene_col = meta$burden_gene_col,
      burden_p_col = meta$burden_p_col, n_periph_input = 0L, n_periph_kept = 0L,
      empty_reason = "no_peripheral_candidates_detected")
  } else {
    calc <- calc_pair(mat_sig = med$mat.sig, mat_p = med$mat.p,
      mat_q = if (is_mdact) q else NULL, p_burden = p_burden,
      periph_candidates = med$periph_candidate, periph_mode = meta$periph_mode,
      burden_threshold = meta$burden_threshold, burden_gene_col = meta$burden_gene_col,
      burden_p_col = meta$burden_p_col, show_progress = show_progress, verbose = verbose)
  }
  if (is_mdact) calc <- .attach_pair_qvalues(calc, q)
  out <- result
  out$med_result <- out$med_gene <- med
  out$calc_result <- out$calc_pair <- calc
  if (is_mdact) out$fdr_context$target_fdr <- target_fdr
  out
}