# Run from the project root after installing the working tree into .validation/asthma-library.
.libPaths(c('DANDELIONdev2/.validation/asthma-library', 'DANDELIONdev2/.validation/library', .libPaths()))
library(DANDELIONdev2)
library(data.table)
library(dplyr)
data.table::setDTthreads(1)
root <- normalizePath('.', winslash = '/')
repo <- file.path(root, 'DANDELIONdev2')
base <- file.path(root, 'DACT_confirm')
out <- file.path(repo, '.validation/results/asthma_regression_20261102')
dir.create(out, recursive = TRUE, showWarnings = FALSE)
stopifnot(as.character(packageVersion('DANDELIONdev2')) == '0.1.4',
          grepl('asthma-library', find.package('DANDELIONdev2'), fixed = TRUE))
phase <- commandArgs(trailingOnly = TRUE)[1]
input_file <- file.path(out, 'inputs.rds')
manifest_file <- file.path(out, 'manifest.rds')
pair_key <- function(x) paste(x$periph_cand, x$med_gene, sep = '|')

if (phase == 'prepare') {
  runs <- list()
  for (method in c('DACT', 'MDACT')) for (mask in c('M1.001', 'M1.1', 'M3.1')) {
    folder <- if (method == 'DACT') 'DANDELION_results_DACT' else 'DANDELION_results'
    path <- file.path(base, folder, paste0('Asthma_', mask, '_CD4stim8hr__dandelion_result_fdr_0.1.rds'))
    old <- readRDS(path)
    key <- paste(mask, method, sep = '_')
    runs[[key]] <- list(key = key, mask = mask, method = method, path = path,
      candidates = colnames(old$med_result$mat.p), rows = rownames(old$med_result$mat.p),
      burden_threshold = old$calc_pair$meta$burden_threshold)
    stopifnot(old$calc_pair$meta$periph_mode == 'GENE',
              old$calc_pair$meta$burden_threshold == 2.7e-6)
    if (method == 'MDACT') stopifnot(old$fdr_context$target_fdr == .1)
    cat('HISTORY', key, dim(old$med_result$mat.p), nrow(old$calc_pair$gene_pair), '\n')
    rm(old); gc()
  }
  genes <- fread(file.path(base, 'reference/gene_position_hg38_v43_all_chrs.tsv.gz')) %>%
    filter(gene_type %in% c('lncRNA', 'protein_coding'), CHR %in% paste0('chr', 1:22)) %>%
    select(gene_id, gene_name, CHR, start, end, gene_length, gene_type, strand) %>%
    distinct(gene_id, .keep_all = TRUE) %>% distinct(gene_name, .keep_all = TRUE) %>%
    rename(Chromosome = CHR) %>% as.data.frame()
  burdens <- lapply(c('M1.001', 'M1.1', 'M3.1'), function(mask)
    as.data.frame(fread(file.path(base, 'Burden_sumstats', paste0('Asthma_UKB_450K_WES_', mask, '_burden_sumstats.tsv')))))
  names(burdens) <- c('M1.001', 'M1.1', 'M3.1')
  raw <- as.data.frame(readRDS(file.path(base, 'trans_p_matrix/CD4stim8hr_Zhu_2025_sceptre_trans_p_mat.rds')))
  candidates <- unique(unlist(lapply(runs, `[[`, 'candidates'), use.names = FALSE))
  stopifnot(!anyDuplicated(raw$response_id), all(candidates %in% names(raw)))
  p <- as.matrix(raw[, candidates, drop = FALSE]); rownames(p) <- raw$response_id
  rm(raw); gc()
  saveRDS(list(p = p, genes = genes, burdens = burdens), input_file, compress = FALSE)
  saveRDS(runs, manifest_file)
  inputs <- c(list.files(file.path(base, 'Burden_sumstats'), '^Asthma_', full.names = TRUE),
    file.path(base, 'trans_p_matrix/CD4stim8hr_Zhu_2025_sceptre_trans_p_mat.rds'),
    file.path(base, 'reference/gene_position_hg38_v43_all_chrs.tsv.gz'), vapply(runs, `[[`, '', 'path'))
  hashes <- tools::md5sum(c(inputs, list.files(file.path(repo, 'R'), full.names = TRUE)))
  fwrite(data.frame(file = names(hashes), md5 = unname(hashes)), file.path(out, 'provenance.tsv'), sep = '\t')
  writeLines(capture.output(sessionInfo()), file.path(out, 'sessionInfo.txt'))
  writeLines(system2('git', c('-C', 'DANDELIONdev2', 'diff', '--', 'R'), stdout = TRUE), file.path(out, 'working_tree.patch'))
  cat('PREPARED', dim(p), 'max gene span', max(genes$end - genes$start), '\n')
  quit(save = 'no')
}

input <- readRDS(input_file)
runs <- readRDS(manifest_file)
make_args <- function(run, ids) list(p_trans = input$p[, ids, drop = FALSE],
  p_burden = input$burdens[[run$mask]], gene_info = input$genes, gene_id_col = 'gene_id',
  periph_candidates = ids, periph_mode = 'GENE', method = run$method, target_fdr = .1,
  dist = 5e6, burden_gene_col = 'gene_id', burden_p_col = 'p_value', n_cores = 1L,
  show_progress = FALSE, verbose = FALSE)
compare_matrix <- function(old, new, label) {
  stopifnot(identical(dimnames(old), dimnames(new)))
  both <- is.finite(old) & is.finite(new)
  delta <- abs(old[both] - new[both])
  data.frame(matrix = label, finite_cells = sum(both), na_mismatches = sum(is.na(old) != is.na(new)),
    changed_exact = sum(old[both] != new[both]), changed_gt_1e12 = sum(delta > 1e-12),
    max_absolute_difference = if (length(delta)) max(delta) else 0)
}

if (phase == 'smoke') {
  for (method in c('DACT', 'MDACT')) {
    run <- runs[[paste('M1.001', method, sep = '_')]]
    ids <- unique(c(head(run$candidates, 3), 'ENSG00000137265'))
    started <- proc.time()[['elapsed']]
    args <- make_args(run, ids)
    direct <- do.call(dandelion, c(args, list(burden_threshold = run$burden_threshold)))
    old <- readRDS(run$path)
    stopifnot(identical(rownames(direct$med_result$mat.p), run$rows))
    print(compare_matrix(old$med_result$mat.p[, ids, drop = FALSE], direct$med_result$mat.p, method))
    cat('SMOKE', method, length(ids), 'seconds', proc.time()[['elapsed']] - started, '\n')
    rm(direct, old); gc()
  }
  quit(save = 'no')
}
stopifnot(phase %in% c('DACT', 'MDACT'))
runs <- runs[vapply(runs, function(x) x$method == phase, logical(1))]
selected_masks <- commandArgs(trailingOnly = TRUE)[-1]
if (length(selected_masks)) runs <- runs[vapply(runs, function(x) x$mask %in% selected_masks, logical(1))]
workers <- as.integer(Sys.getenv('ASTHMA_WORKERS', '6'))
cl <- parallel::makeCluster(workers, outfile = file.path(out, paste0(phase, '_workers.log')))
tryCatch({
  parallel::clusterCall(cl, function(paths, genes, burdens) {
    .libPaths(paths)
    library(DANDELIONdev2)
    assign('asthma_input', list(genes = genes, burdens = burdens), envir = .GlobalEnv)
    NULL
  }, .libPaths(), input$genes, input$burdens)
  previous_summary <- file.path(out, paste0(phase, '_summary.tsv'))
  summaries <- if (file.exists(previous_summary)) split(as.data.frame(fread(previous_summary)), fread(previous_summary)$mask) else list()
  for (run in runs) {
    started <- proc.time()[['elapsed']]
    cat('START', run$key, format(Sys.time()), '\n'); flush.console()
    chunks <- split(run$candidates, ceiling(seq_along(run$candidates) / 24L))
    chunks <- lapply(chunks, function(ids) input$p[, ids, drop = FALSE])
    parts <- parallel::parLapplyLB(cl, chunks, function(p, mask, method) {
      ids <- colnames(p)
      x <- get('asthma_input', envir = .GlobalEnv)
      ans <- med_gene(p_trans = p, p_burden = x$burdens[[mask]],
        gene_info = x$genes, gene_id_col = 'gene_id', periph_candidates = ids,
        periph_mode = 'GENE', method = method, target_fdr = .1, dist = 5e6,
        burden_gene_col = 'gene_id', burden_p_col = 'p_value', n_cores = 1,
        show_progress = FALSE, verbose = FALSE)
      cat('CHUNK', mask, method, length(ids), format(Sys.time()), '\n'); flush.console()
      ans
    }, run$mask, run$method)
    med <- list(periph_candidate = unlist(lapply(parts, `[[`, 'periph_candidate'), use.names = FALSE))
    matrices <- c('mat.sig', 'mat.p', if (phase == 'MDACT') c('mat.p_calibrated', 'mat.q'))
    for (nm in matrices) med[[nm]] <- do.call(cbind, lapply(parts, `[[`, nm))[, run$candidates, drop = FALSE]
    med$periph_candidate <- run$candidates[run$candidates %in% med$periph_candidate]
    if (phase == 'MDACT') {
      med$method <- phase
      med$diagnostics <- bind_rows(lapply(parts, `[[`, 'diagnostics')) %>% as.data.frame()
      fwrite(med$diagnostics, file.path(out, paste0(run$key, '_diagnostics.tsv')), sep = '\t')
    }
    rm(parts); gc()
    stopifnot(identical(rownames(med$mat.p), run$rows))
    burden <- input$burdens[[run$mask]]
    calc <- calc_pair(mat_sig = med$mat.sig, mat_p = med$mat.p, mat_q = med$mat.q,
      p_burden = burden, periph_candidates = med$periph_candidate, periph_mode = 'GENE',
      burden_threshold = run$burden_threshold, burden_gene_col = 'gene_id', burden_p_col = 'p_value',
      show_progress = FALSE, verbose = FALSE)
    fit <- list(med_result = med, calc_result = calc, med_gene = med, calc_pair = calc)
    if (phase == 'MDACT') {
      b <- setNames(burden$p_value, burden$gene_id)
      fit$fdr_context <- list(p_burden = b[rownames(med$mat.p)], target_fdr = .1, method = phase)
    }
    saveRDS(fit, file.path(out, paste0(run$key, '_updated.rds')), compress = FALSE)
    anno <- annotation_gene(calc, gene_info = input$genes, gene_id_col = 'gene_id', symbol_col = 'gene_name',
      show_progress = FALSE, verbose = FALSE)
    fwrite(anno$gene_pair_annotated, file.path(out, paste0(run$key, '_updated_pairs.tsv')), sep = '\t')
    old <- readRDS(run$path)
    checks <- bind_rows(lapply(matrices, function(nm) compare_matrix(old$med_result[[nm]], med[[nm]], nm)))
    fwrite(checks, file.path(out, paste0(run$key, '_matrix_comparison.tsv')), sep = '\t')
    op <- old$calc_pair$gene_pair; np <- calc$gene_pair
    removed <- op[!pair_key(op) %in% pair_key(np), , drop = FALSE] %>% mutate(change = 'removed')
    added <- np[!pair_key(np) %in% pair_key(op), , drop = FALSE] %>% mutate(change = 'added')
    changes <- bind_rows(removed, added) %>%
      mutate(peripheral_symbol = input$genes$gene_name[match(periph_cand, input$genes$gene_id)],
             target_symbol = input$genes$gene_name[match(med_gene, input$genes$gene_id)])
    fwrite(changes, file.path(out, paste0(run$key, '_pair_changes.tsv')), sep = '\t')
    summaries[[run$mask]] <- data.frame(mask = run$mask, method = phase, targets = nrow(med$mat.p),
      exposures = ncol(med$mat.p), old_pairs = nrow(op), updated_pairs = nrow(np),
      added = nrow(added), removed = nrow(removed), old_DPG = length(unique(op$med_gene)),
      updated_DPG = length(unique(np$med_gene)), sig_cell_changes = sum(old$med_result$mat.sig != med$mat.sig),
      same_retained_exposures = setequal(old$med_result$periph_candidate, med$periph_candidate),
      failed_exposures = if (phase == 'MDACT') sum(med$diagnostics$status == 'failed') else NA_integer_,
      elapsed_seconds = proc.time()[['elapsed']] - started)
    print(summaries[[run$mask]]); print(checks); flush.console()
    fwrite(bind_rows(summaries), file.path(out, paste0(phase, '_summary.tsv')), sep = '\t')
    # Verify column batching against the public end-to-end function on actual data.
    ids <- head(run$candidates, 3)
    direct <- do.call(dandelion, c(make_args(run, ids), list(burden_threshold = run$burden_threshold)))
    for (nm in matrices) stopifnot(identical(direct$med_result[[nm]], med[[nm]][, ids, drop = FALSE]))
    dp <- direct$calc_pair$gene_pair
    subset_pairs <- np[np$periph_cand %in% ids, , drop = FALSE]
    rownames(dp) <- rownames(subset_pairs) <- NULL
    stopifnot(setequal(pair_key(dp), pair_key(subset_pairs)))
    if (nrow(dp)) {
      stopifnot(setequal(names(dp), names(subset_pairs)))
      stopifnot(isTRUE(all.equal(dp[, names(subset_pairs), drop = FALSE], subset_pairs, tolerance = 1e-12)))
    }
    cat('PASS batching vs dandelion:', run$key, '\n'); flush.console()
    rm(old, fit, med, calc, anno, direct); gc()
  }
}, finally = parallel::stopCluster(cl))
cat('COMPLETE', phase, format(Sys.time()), '\n')