# Audit completed Asthma reruns against their corresponding historical results.
.libPaths(c('DANDELIONdev2/.validation/asthma-library', 'DANDELIONdev2/.validation/library', .libPaths()))
library(DANDELIONdev2)
library(data.table)
library(dplyr)
data.table::setDTthreads(1)
out <- 'DANDELIONdev2/.validation/results/asthma_regression_20261102'
runs <- readRDS(file.path(out, 'manifest.rds'))
input <- readRDS(file.path(out, 'inputs.rds'))
args <- commandArgs(trailingOnly = TRUE)
runs <- runs[vapply(runs, function(x) x$method == args[1] && (length(args) == 1 || x$mask %in% args[-1]), logical(1))]
key <- function(x) paste(x$periph_cand, x$med_gene, sep = '|')
qfit <- function(p, lfdr) {
  q <- try(qvalue::qvalue(p, lfdr.out = lfdr), silent = TRUE)
  if (inherits(q, 'try-error')) q <- qvalue::qvalue(p, pi0 = 1, lfdr.out = lfdr)
  q
}
for (run in runs) {
  cat('AUDIT', run$key, '\n'); flush.console()
  old <- readRDS(run$path)
  new <- readRDS(file.path(out, paste0(run$key, '_updated.rds')))
  op <- old$calc_pair$gene_pair; np <- new$calc_pair$gene_pair
  shared <- intersect(key(op), key(np))
  left <- op[match(shared, key(op)), , drop = FALSE]
  right <- np[match(shared, key(np)), names(op), drop = FALSE]
  rownames(left) <- rownames(right) <- NULL
  numeric_columns <- names(left)[vapply(left, is.numeric, logical(1))]
  common_checks <- bind_rows(lapply(numeric_columns, function(nm) {
    delta <- abs(left[[nm]] - right[[nm]])
    data.frame(field = nm, shared_pairs = length(shared), max_difference = if (length(delta)) max(delta) else 0,
      changed_gt_1e12 = sum(delta > 1e-12))
  }))
  fwrite(common_checks, file.path(out, paste0(run$key, '_shared_pair_comparison.tsv')), sep = '\t')
  op_meta <- old$calc_pair$meta; np_meta <- new$calc_pair$meta
  op_meta$timestamp <- np_meta$timestamp <- NULL
  cat('METADATA', paste(all.equal(op_meta, np_meta), collapse = '; '), '\n')
  if (run$method == 'MDACT') {
    od <- old$med_result$diagnostics; nd <- new$med_result$diagnostics
    nd <- nd[match(od$exposure, nd$exposure), names(od), drop = FALSE]
    rownames(od) <- rownames(nd) <- NULL
    cat('DIAGNOSTICS', paste(all.equal(od, nd, tolerance = 1e-12), collapse = '; '), '\n')
    stopifnot(setequal(key(op), key(np)), isTRUE(all.equal(left, right, tolerance = 1e-12)),
      isTRUE(all.equal(od, nd, tolerance = 1e-12)), isTRUE(all.equal(old$fdr_context, new$fdr_context)))
  } else {
    changes <- as.data.frame(fread(file.path(out, paste0(run$key, '_pair_changes.tsv'))))
    changes$old_qvalue <- changes$updated_qvalue <- rep(NA_real_, nrow(changes))
    qrows <- vector('list', length(run$candidates))
    for (j in seq_along(run$candidates)) {
      p_old <- old$med_result$mat.p[, j]; p_new <- new$med_result$mat.p[, j]
      ok_old <- is.finite(p_old); ok_new <- is.finite(p_new)
      qo <- qn <- rep(NA_real_, length(p_old))
      fo <- qfit(p_old[ok_old], TRUE); fn <- qfit(p_new[ok_new], FALSE)
      qo[ok_old] <- fo$qvalues; qn[ok_new] <- fn$qvalues
      stopifnot(identical(unname(which(qo <= .1)), unname(which(old$med_result$mat.sig[, j] == 1))),
        identical(unname(which(qn <= .1)), unname(which(new$med_result$mat.sig[, j] == 1))))
      both <- is.finite(qo) & is.finite(qn)
      qrows[[j]] <- data.frame(exposure = run$candidates[j], old_pi0 = fo$pi0, updated_pi0 = fn$pi0,
        max_q_difference = max(abs(qo[both] - qn[both])),
        changed_q_gt_1e12 = sum(abs(qo[both] - qn[both]) > 1e-12),
        old_hits = sum(qo <= .1, na.rm = TRUE), updated_hits = sum(qn <= .1, na.rm = TRUE))
      ix <- which(changes$periph_cand == run$candidates[j])
      if (length(ix)) {
        rows <- match(changes$med_gene[ix], rownames(old$med_result$mat.p))
        changes$old_qvalue[ix] <- qo[rows]; changes$updated_qvalue[ix] <- qn[rows]
      }
    }
    if (nrow(changes)) {
      idx <- cbind(match(changes$med_gene, rownames(old$med_result$mat.p)),
                   match(changes$periph_cand, colnames(old$med_result$mat.p)))
      changes$old_DACT_p <- old$med_result$mat.p[idx]
      changes$updated_DACT_p <- new$med_result$mat.p[idx]
      changes$trans_p <- input$p[cbind(match(changes$med_gene, rownames(input$p)),
                                     match(changes$periph_cand, colnames(input$p)))]
    }
    fwrite(changes, file.path(out, paste0(run$key, '_pair_changes_with_qvalues.tsv')), sep = '\t')
    fwrite(bind_rows(qrows), file.path(out, paste0(run$key, '_qvalue_comparison.tsv')), sep = '\t')
    cat('PASS all historical and updated DACT significance flags reproduced from scores\n')
  }
  # Include a selected exposure and an unselected example in the end-to-end check.
  ids <- unique(c(head(np$periph_cand, 1), head(run$candidates, 1)))
  direct <- dandelion(p_trans = input$p[, ids, drop = FALSE], p_burden = input$burdens[[run$mask]],
    gene_info = input$genes, gene_id_col = 'gene_id', periph_candidates = ids, periph_mode = 'GENE',
    method = run$method, target_fdr = .1, dist = 5e6, burden_gene_col = 'gene_id', burden_p_col = 'p_value',
    burden_threshold = run$burden_threshold, n_cores = 1, show_progress = FALSE, verbose = FALSE)
  matrices <- c('mat.p', 'mat.sig', if (run$method == 'MDACT') c('mat.q', 'mat.p_calibrated'))
  for (nm in matrices) stopifnot(identical(direct$med_result[[nm]], new$med_result[[nm]][, ids, drop = FALSE]))
  dp <- direct$calc_pair$gene_pair; sub <- np[np$periph_cand %in% ids, names(dp), drop = FALSE]
  sub <- sub[match(key(dp), key(sub)), , drop = FALSE]
  rownames(dp) <- rownames(sub) <- NULL
  stopifnot(isTRUE(all.equal(dp, sub, tolerance = 1e-12)))
  cat('PASS direct public dandelion() matrices and selected pairs:', run$key, '\n'); flush.console()
  rm(old, new, direct); gc()
}
cat('AUDIT COMPLETE\n')