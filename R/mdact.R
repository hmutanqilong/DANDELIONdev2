# M-DACT: Yang et al. (2025), section 3.2.3, equations 7-8.
# HDMT supplies the proportion estimator; qvalue remains per exposure.
.mdact_cdf <- function(t, p_a, p_b, proportions) {
  a <- unname(proportions["alpha01"])
  b <- unname(proportions["alpha10"])
  c <- unname(proportions["alpha00"])
  null_mass <- a + b + c
  alt_mass <- max(0, 1 - null_mass)
  coef_b <- if (b == 0) 0 else b / (b + alt_mass)
  coef_a <- if (a == 0) 0 else a / (a + alt_mass)
  coef_00 <- c - coef_b * (c + a) - coef_a * (c + b)
  f00 <- mdact_f00(t, a, b, c)
  f10 <- if (coef_b == 0) 0 else mdact_marginal(t, p_a, b, a, c)
  f01 <- if (coef_a == 0) 0 else mdact_marginal(t, p_b, a, b, c)
  (coef_b * f10 + coef_a * f01 + coef_00 * f00) / null_mass
}

# A bounded upper envelope repairs finite-sample CDF decreases.
.mdact_monotone_cdf <- function(score, raw_cdf) {
  ord <- order(score)
  p <- numeric(length(score))
  p[ord] <- pmin(1, cummax(pmax(0, raw_cdf[ord])))
  p
}

.mdact_fit <- function(p_a, p_b, proportions = NULL) {
  if (!is.numeric(p_a) || !is.numeric(p_b) || length(p_a) != length(p_b) ||
      length(p_a) < 2L || any(!is.finite(c(p_a, p_b))) ||
      any(c(p_a, p_b) < 0 | c(p_a, p_b) > 1)) {
    stop("MDACT requires at least two aligned, finite P-value pairs in [0,1].")
  }
  warnings_seen <- character()
  if (is.null(proportions)) {
    est <- withCallingHandlers(HDMT::null_estimation(cbind(p_a, p_b)), warning = function(w) {
      warnings_seen <<- union(warnings_seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    proportions <- unlist(est[c("alpha10", "alpha01", "alpha00")])
  }
  weights <- proportions[c("alpha10", "alpha01", "alpha00")]
  if (any(!is.finite(weights)) || any(weights < 0) ||
      sum(weights) <= 0 || sum(weights) > 1 + 1e-10) {
    stop("Estimated MDACT null proportions are not a valid probability mixture.")
  }
  score <- weights["alpha01"] * p_a + weights["alpha10"] * p_b +
    weights["alpha00"] * pmax(p_a, p_b)^2
  raw_cdf <- .mdact_cdf(score, p_a, p_b, weights)
  if (any(!is.finite(raw_cdf))) stop("MDACT CDF contains nonfinite estimates.")
  p <- .mdact_monotone_cdf(score, raw_cdf)
  q_status <- "qvalue"
  q_obj <- tryCatch(qvalue::qvalue(p, lfdr.out = FALSE), error = function(e) e)
  if (inherits(q_obj, "error")) {
    warnings_seen <- union(warnings_seen, paste("qvalue error:", conditionMessage(q_obj)))
    q_obj <- qvalue::qvalue(p, pi0 = 1, lfdr.out = FALSE)
    q_status <- "qvalue_pi0_1_fallback"
  }
  list(score = unname(score), p = unname(p), q = q_obj$qvalues,
       proportions = weights, pi0 = q_obj$pi0, q_status = q_status,
       warnings = warnings_seen, cdf_diagnostics = c(raw_min = min(raw_cdf),
       raw_max = max(raw_cdf), decreasing_steps = sum(diff(raw_cdf[order(score)]) < -1e-10),
       max_repair = max(abs(p - raw_cdf))))
}

.mdact_diagnostic <- function(id, n = 0L, status = "skipped") {
  data.frame(exposure = id, n_tested = as.integer(n), status = status,
    alpha10 = NA_real_, alpha01 = NA_real_, alpha00 = NA_real_,
    qvalue_pi0 = NA_real_, qvalue_path = NA_character_, raw_cdf_min = NA_real_,
    raw_cdf_max = NA_real_, decreasing_steps = NA_integer_, max_cdf_repair = NA_real_,
    message = if (status == "skipped") "No valid distal pairs or exposure coordinates." else "",
    stringsAsFactors = FALSE)
}

.mdact_exposure <- function(id, row_idx, p_a, p_b, n_rows, target_fdr) {
  fit <- tryCatch(.mdact_fit(p_a, p_b), error = function(e) e)
  diagnostic <- .mdact_diagnostic(id, length(p_a), "ok")
  if (inherits(fit, "error")) {
    diagnostic$status <- "failed"
    diagnostic$message <- conditionMessage(fit)
    return(list(id = id, diagnostic = diagnostic))
  }
  diagnostic[c("alpha10", "alpha01", "alpha00")] <- as.list(fit$proportions)
  diagnostic$qvalue_pi0 <- fit$pi0
  diagnostic$qvalue_path <- fit$q_status
  diagnostic$raw_cdf_min <- fit$cdf_diagnostics["raw_min"]
  diagnostic$raw_cdf_max <- fit$cdf_diagnostics["raw_max"]
  diagnostic$decreasing_steps <- as.integer(fit$cdf_diagnostics["decreasing_steps"])
  diagnostic$max_cdf_repair <- fit$cdf_diagnostics["max_repair"]
  diagnostic$message <- paste(fit$warnings, collapse = "; ")
  p_vec <- calibrated_vec <- q_vec <- rep(NA_real_, n_rows)
  p_vec[row_idx] <- fit$score
  calibrated_vec[row_idx] <- fit$p
  q_vec[row_idx] <- fit$q
  sig_vec <- integer(n_rows)
  sig_vec[row_idx[which(fit$q <= target_fdr)]] <- 1L
  list(id = id, p_vec = p_vec, calibrated_vec = calibrated_vec, q_vec = q_vec,
       sig_vec = sig_vec, diagnostic = diagnostic)
}

# Join by both IDs, never by row order; annotation preserves these columns.
.attach_pair_qvalues <- function(calc_result, mat_q) {
  for (nm in c("pairs_dact", "gene_pair")) {
    pairs <- calc_result[[nm]]
    ix <- cbind(match(pairs$med_gene, rownames(mat_q)),
                match(pairs$periph_cand, colnames(mat_q)))
    if (anyNA(ix)) stop("Pair identifiers are missing from mat_q.")
    pairs$DANDELION_qvalue <- unname(mat_q[ix])
    calc_result[[nm]] <- pairs
  }
  calc_result
}
.validate_mat_q <- function(mat_q, mat_p) {
  if (!is.matrix(mat_q) || !is.numeric(mat_q) ||
      !identical(dimnames(mat_q), dimnames(mat_p)) || !identical(dim(mat_q), dim(mat_p))) {
    stop("mat_q must be a numeric matrix with the same dimensions and IDs as mat_p.")
  }
  if (any(!is.na(mat_q) & (!is.finite(mat_q) | mat_q < 0 | mat_q > 1))) {
    stop("mat_q must contain q-values in [0,1] or NA.")
  }
}
