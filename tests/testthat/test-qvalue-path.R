for (method in c("DACT", "MDACT")) {
  for (mode in c("GENE", "SNP")) {
    test_that(paste(method, mode, "scans and threshold updates do not require local FDR"), {
      if (method == "MDACT") skip_if_not_installed("HDMT", minimum_version = "1.0.5")
      args <- mdact_args(mode)
      args$method <- method
      baseline <- do.call(dandelion, args)
      expected <- update_fdr(baseline, 0.05, show_progress = FALSE, verbose = FALSE,
        p_burden = if (method == "DACT") args$p_burden else NULL)

      lfdr_calls <- 0L
      local_mocked_bindings(lfdr = function(...) {
        lfdr_calls <<- lfdr_calls + 1L
        stop("Local FDR is not needed for mediation selection.")
      }, .package = "qvalue")

      actual <- suppressWarnings(do.call(dandelion, args))
      expect_equal(actual$med_result, baseline$med_result)
      updated <- update_fdr(baseline, 0.05, show_progress = FALSE, verbose = FALSE,
        p_burden = if (method == "DACT") args$p_burden else NULL)
      expect_equal(updated$med_result, expected$med_result)
      expect_equal(updated$calc_pair$pairs_dact, expected$calc_pair$pairs_dact)
      expect_identical(lfdr_calls, 0L)
    })

    test_that(paste(method, mode, "pi0=1 fallback also avoids local FDR"), {
      if (method == "MDACT") skip_if_not_installed("HDMT", minimum_version = "1.0.5")
      original_qvalue <- qvalue::qvalue
      fallback_calls <- lfdr_calls <- 0L
      local_mocked_bindings(qvalue = function(p, pi0 = NULL, ...) {
        if (is.null(pi0)) stop("Forced pi0 estimation failure.")
        fallback_calls <<- fallback_calls + 1L
        original_qvalue(p, pi0 = pi0, ...)
      }, lfdr = function(...) {
        lfdr_calls <<- lfdr_calls + 1L
        stop("Local FDR must not run during fallback.")
      }, .package = "qvalue")
      args <- mdact_args(mode)
      args$method <- method
      fit <- do.call(dandelion, args)
      expect_true(all(is.finite(fit$med_result$mat.p[!is.na(args$p_trans)])))
      updated <- update_fdr(fit, 0.05, show_progress = FALSE, verbose = FALSE,
        p_burden = if (method == "DACT") args$p_burden else NULL)
      args$target_fdr <- 0.05
      direct <- do.call(dandelion, args)
      expect_equal(updated$med_result, direct$med_result)
      expect_gt(fallback_calls, 0L)
      expect_identical(lfdr_calls, 0L)
    })
  }
}

