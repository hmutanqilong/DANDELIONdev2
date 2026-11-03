.libPaths(c('DANDELIONdev2/.validation/asthma-library', 'DANDELIONdev2/.validation/library', .libPaths()))
library(DANDELIONdev2)
library(data.table)
data.table::setDTthreads(1)
out <- 'DANDELIONdev2/.validation/results/asthma_regression_20261102'
x <- readRDS(file.path(out, 'inputs.rds'))
runs <- readRDS(file.path(out, 'manifest.rds'))
ns <- asNamespace('DANDELIONdev2')
legacy <- new.env(parent = ns)
head_source <- system2('git', c('-C', 'DANDELIONdev2', 'show', 'HEAD:R/main_function.R'), stdout = TRUE)
eval(parse(text = head_source), envir = legacy)
unit99 <- new.env(parent = ns)
source_now <- readLines('DANDELIONdev2/R/main_function.R', warn = FALSE)
eval(parse(text = gsub('1 - 1e-15', '0.99', source_now, fixed = TRUE)), envir = unit99)
summary <- list()
for (mask in c('M1.001', 'M1.1', 'M3.1')) {
 run <- runs[[paste0(mask, '_DACT')]]
 ids <- unique(c(head(run$candidates, 3), 'ENSG00000137265'))
 a <- list(p_trans = x$p[, ids, drop = FALSE], p_burden = x$burdens[[mask]],
   gene_info = x$genes, gene_id_col = 'gene_id', periph_candidates = ids, periph_mode = 'GENE',
   method = 'DACT', target_fdr = .1, dist = 5e6, burden_gene_col = 'gene_id', burden_p_col = 'p_value',
   n_cores = 1L, show_progress = FALSE, verbose = FALSE)
 old <- readRDS(run$path)$med_result
 for (variant in c('HEAD_before_changes', 'updated_only_restore_P1_to_099')) {
  fn <- if (variant == 'HEAD_before_changes') legacy$med_gene else unit99$med_gene
  fit <- do.call(fn, a)
  ref <- old$mat.p[, ids, drop = FALSE]
  ok <- is.finite(ref) & is.finite(fit$mat.p)
  summary[[paste(mask, variant)]] <- data.frame(mask = mask, variant = variant, exposures = length(ids),
    na_mismatches = sum(is.na(ref) != is.na(fit$mat.p)),
    max_score_difference = max(abs(ref[ok] - fit$mat.p[ok])),
    significance_changes = sum(old$mat.sig[, ids, drop = FALSE] != fit$mat.sig))
  print(summary[[paste(mask, variant)]])
 }
 rm(old); gc()
}
fwrite(rbindlist(summary), file.path(out, 'DACT_endpoint_attribution.tsv'), sep = '\t')
# Count endpoint values only among pairs actually tested in each historical analysis.
endpoints <- list()
for (mask in c('M1.001', 'M1.1', 'M3.1')) {
 run <- runs[[paste0(mask, '_DACT')]]
 old <- readRDS(run$path)$med_result
 b <- x$burdens[[mask]]
 bp <- b$p_value[match(rownames(old$mat.p), b$gene_id)]
 per <- lapply(seq_len(ncol(old$mat.p)), function(j) {
  ok <- is.finite(old$mat.p[,j])
  pa <- x$p[rownames(old$mat.p)[ok], colnames(old$mat.p)[j]]
  pb <- bp[ok]
  data.frame(exposure = colnames(old$mat.p)[j], n_valid = sum(ok),
    trans_zero = sum(pa == 0), trans_one = sum(pa == 1), burden_zero = sum(pb == 0), burden_one = sum(pb == 1))
 })
 z <- rbindlist(per)
 fwrite(z, file.path(out, paste0(mask, '_DACT_input_endpoints.tsv')), sep = '\t')
 endpoints[[mask]] <- z[, .(mask = mask, min_valid = min(n_valid),
   exposures_with_trans_one = sum(trans_one > 0), exposures_with_burden_one = sum(burden_one > 0),
   trans_zeros = sum(trans_zero), trans_ones = sum(trans_one), burden_zeros = sum(burden_zero), burden_ones = sum(burden_one))]
 rm(old); gc()
}
fwrite(rbindlist(endpoints), file.path(out, 'DACT_endpoint_summary.tsv'), sep = '\t')
print(rbindlist(endpoints))