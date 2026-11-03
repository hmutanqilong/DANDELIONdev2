# Run from the DANDELIONdev2 repository root.
# Phases: prepare, baseline, dact, mdact, mdact005, compare.
phase <- commandArgs(trailingOnly = TRUE)[1]
repo <- normalizePath(".", winslash = "/")
lib <- file.path(repo, ".validation/library")
baseline_lib <- file.path(repo, ".validation/baseline-library")
.libPaths(c(if (phase == "baseline") baseline_lib, file.path(repo, ".validation/final-library"), lib, .libPaths()))
library(DANDELIONdev2)
library(data.table)
library(dplyr)
root <- file.path(repo, "test_datasets_and_code/gene_level")
outdir <- file.path(repo, ".validation/results/gene_level")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
prefix <- "T1D_M1.001_CD4stim8hr"
original_path <- file.path(root, "original_result", paste0(prefix, "__dandelion_result_fdr_0.1.rds"))
input_path <- file.path(outdir, "prepared_inputs.rds")
strip_time <- function(x) {
  if (!is.list(x) || is.data.frame(x)) return(x)
  if ("timestamp" %in% names(x)) x$timestamp <- NULL
  lapply(x, strip_time)
}
check_equal <- function(a, b, label, tolerance = 1e-12) {
  check <- all.equal(a, b, tolerance = tolerance)
  if (!isTRUE(check)) stop(label, ": ", paste(check, collapse = "; "))
  cat("PASS:", label, "\n")
}
annotate <- function(fit, info) annotation_gene(fit$calc_pair, gene_info = info,
  gene_id_col = "gene_id", symbol_col = "gene_name", show_progress = FALSE, verbose = FALSE)

if (phase == "prepare") {
  original <- readRDS(original_path)
  candidates <- original$med_result$periph_candidate
  stopifnot(length(candidates) == 1295L)
  gene_info <- fread(file.path(root, "gene_position_hg38_v43_all_chrs.tsv.gz")) %>%
    filter(gene_type %in% c("lncRNA", "protein_coding")) %>%
    select(gene_id, gene_name, CHR, start, end, gene_length, gene_type, strand) %>%
    filter(CHR %in% paste0("chr", 1:22)) %>%
    distinct(gene_id, .keep_all = TRUE) %>% distinct(gene_name, .keep_all = TRUE) %>%
    rename(Chromosome = CHR) %>% as.data.frame()
  burden <- fread(file.path(root, "T1D_UKB_450K_WES_M1.001_burden_sumstats.tsv")) %>% as.data.frame()
  raw <- readRDS(file.path(root, "CD4stim8hr_Zhu_2025_sceptre_trans_p_mat.rds")) %>% as.data.frame()
  ids <- raw$response_id
  p <- as.matrix(raw[, candidates, drop = FALSE])
  rownames(p) <- ids
  rm(raw, original); gc()
  args <- list(p_trans = p, periph_mode = "GENE", periph_candidates = candidates,
    p_burden = burden, burden_gene_col = "gene_id", burden_p_col = "p_value",
    gene_info = gene_info, gene_id_col = "gene_id", target_fdr = 0.1,
    dist = 5e6, burden_threshold = 2.7e-6, n_cores = 1,
    show_progress = FALSE, verbose = TRUE)
  saveRDS(args, input_path, compress = FALSE)
  cat("Prepared", nrow(p), "target rows and", ncol(p), "exposures.\n")
} else if (phase %in% c("baseline", "dact", "mdact", "mdact005")) {
  args <- readRDS(input_path)
  if (startsWith(phase, "mdact")) {
    args$method <- "MDACT"
    args$n_cores <- 4L
    args$parallel_backend <- "psock"
  }
  if (phase == "mdact005") args$target_fdr <- 0.05
  started <- proc.time()[["elapsed"]]
  if (phase == "dact") {
    # Validate every exposure with the unchanged DACT worker. Split the input
    # columns outside the package so workers do not duplicate full matrices.
    workers <- min(20L, parallel::detectCores())
    cl <- parallel::makeCluster(workers, outfile = file.path(repo, ".validation/dact-workers.log"))
    parts <- tryCatch({
      parallel::clusterCall(cl, function(paths, input) {
        .libPaths(paths)
        loadNamespace("DANDELIONdev2")
        assign("validation_input", readRDS(input), envir = .GlobalEnv)
        NULL
      }, .libPaths(), input_path)
      chunks <- split(args$periph_candidates,
        ceiling(seq_along(args$periph_candidates) / ceiling(length(args$periph_candidates)/(workers*4L))))
      parallel::parLapplyLB(cl, chunks, function(ids) {
        a <- get("validation_input", envir = .GlobalEnv)
        a$periph_candidates <- ids
        a$p_trans <- a$p_trans[, ids, drop = FALSE]
        a$burden_threshold <- NULL
        a$verbose <- FALSE
        res <- do.call(DANDELIONdev2::med_gene, a)
        cat("Completed DACT exposures:", length(ids), "\n")
        res
      })
    }, finally = parallel::stopCluster(cl))
    med <- list(periph_candidate = unlist(lapply(parts, "[[", "periph_candidate"), use.names=FALSE),
      mat.sig = do.call(cbind,lapply(parts,"[[","mat.sig")),
      mat.p = do.call(cbind,lapply(parts,"[[","mat.p")))
    med$mat.sig <- med$mat.sig[,args$periph_candidates,drop=FALSE]
    med$mat.p <- med$mat.p[,args$periph_candidates,drop=FALSE]
    med$periph_candidate <- args$periph_candidates[args$periph_candidates %in% med$periph_candidate]
    calc <- calc_pair(mat_sig=med$mat.sig,mat_p=med$mat.p,p_burden=args$p_burden,
      periph_candidates=med$periph_candidate,periph_mode="GENE",
      burden_threshold=args$burden_threshold,burden_gene_col=args$burden_gene_col,
      burden_p_col=args$burden_p_col,show_progress=FALSE,verbose=FALSE)
    fit <- list(med_result=med,calc_result=calc,med_gene=med,calc_pair=calc)
  } else fit <- do.call(dandelion, args)
  elapsed <- proc.time()[["elapsed"]] - started
  anno <- annotate(fit, args$gene_info)
  pairs <- anno$gene_pair_annotated
  saveRDS(fit, file.path(outdir, paste0(phase, "_result.rds")))
  saveRDS(anno, file.path(outdir, paste0(phase, "_annotated.rds")))
  fwrite(pairs, file.path(outdir, paste0(phase, "_gene_pairs.tsv")), sep = "\t")
  summary <- data.frame(run = phase, target_fdr = args$target_fdr, pairs = nrow(pairs),
    DPG = length(unique(pairs$med_gene)), IRF4_pairs = sum(pairs$periph_anno == "IRF4"),
    elapsed_seconds = elapsed)
  fwrite(summary, file.path(outdir, paste0(phase, "_summary.tsv")), sep = "\t")
  if (startsWith(phase,"mdact")) {
    fwrite(fit$med_result$diagnostics, file.path(outdir, paste0(phase, "_diagnostics.tsv")), sep = "\t")
    stopifnot(!any(fit$med_result$diagnostics$status == "failed"))
  }
  print(summary)
} else if (phase == "compare") {
  args <- readRDS(input_path)
  original <- readRDS(original_path)

  dact <- readRDS(file.path(outdir, "dact_result.rds"))

  check_equal(strip_time(original), strip_time(dact), "default DACT reproduces supplied RDS")
  supplied <- fread(file.path(root, "original_result", paste0(prefix, "__dandelion_gene_pairs_fdr_0.1.tsv"))) %>% as.data.frame()
  actual <- readRDS(file.path(outdir, "dact_annotated.rds"))$gene_pair_annotated
  check_equal(supplied, actual, "DACT annotated pairs reproduce supplied TSV")
  baseline_summary <- data.frame(run="supplied_DACT",target_fdr=.1,pairs=nrow(supplied),
    DPG=length(unique(supplied$med_gene)),IRF4_pairs=sum(supplied$periph_anno=="IRF4"),elapsed_seconds=NA_real_)
  fwrite(baseline_summary,file.path(outdir,"baseline_summary.tsv"),sep="\t")
  rm(original, dact); gc()
  fit <- readRDS(file.path(outdir, "mdact_result.rds"))
  direct <- readRDS(file.path(outdir, "mdact005_result.rds"))
  original_q <- fit$med_result$mat.q
  started <- proc.time()[["elapsed"]]
  lower <- update_fdr(fit, .05, show_progress = FALSE, verbose = FALSE)
  elapsed <- proc.time()[["elapsed"]] - started
  check_equal(strip_time(lower), strip_time(direct), "0.1 -> 0.05 equals a direct MDACT run")
  check_equal(annotate(lower,args$gene_info)$gene_pair_annotated,
              annotate(direct,args$gene_info)$gene_pair_annotated, "updated annotations and regions")
  higher <- update_fdr(lower, .1, show_progress = FALSE, verbose = FALSE)
  check_equal(strip_time(higher), strip_time(fit), "0.05 -> 0.1 recovers all original results")
  check_equal(fit$med_result$mat.q, original_q, "original result remains unchanged")
  saveRDS(lower,file.path(outdir,"mdact_updated_005_result.rds"))
  lower_anno <- annotate(lower,args$gene_info)
  saveRDS(lower_anno,file.path(outdir,"mdact_updated_005_annotated.rds"))
  fwrite(lower_anno$gene_pair_annotated,file.path(outdir,"mdact_updated_005_gene_pairs.tsv"),sep="\t")
  cat("FDR update elapsed seconds:", elapsed, "\n")
  pairs <- annotate(fit,args$gene_info)$gene_pair_annotated
  pairs$trans_pval <- args$p_trans[cbind(match(pairs$med_gene,rownames(args$p_trans)),
                                        match(pairs$periph_cand,colnames(args$p_trans)))]
  irf4 <- pairs %>% filter(periph_anno == "IRF4")
  fwrite(irf4,file.path(outdir,"IRF4_MDACT_evidence.tsv"),sep="\t")
  diag <- data.frame(pairs=nrow(pairs),DPG=length(unique(pairs$med_gene)),
    both_raw_p_ge_005=sum(pairs$trans_pval >= .05 & pairs$burden_pval >= .05),
    both_raw_p_lt_005=sum(pairs$trans_pval < .05 & pairs$burden_pval < .05),
    max_trans_p=max(pairs$trans_pval),max_burden_p=max(pairs$burden_pval),
    update_seconds=elapsed)
  fwrite(diag,file.path(outdir,"evidence_summary.tsv"),sep="\t")
  summaries <- lapply(c("baseline","dact","mdact","mdact005"),function(nm)
    fread(file.path(outdir,paste0(nm,"_summary.tsv"))))
  fwrite(rbindlist(summaries),file.path(outdir,"comparison_summary.tsv"),sep="\t")
  capture.output(sessionInfo(),file=file.path(outdir,"sessionInfo.txt"))
  print(diag)
} else stop("Unknown phase: ", phase)
