# Reproduce the supplied Ribs SNP analysis without changing source inputs.
phase <- commandArgs(trailingOnly = TRUE)[1]
repo <- normalizePath(".", winslash = "/")
.libPaths(c(if (phase == "baseline") file.path(repo, ".validation/baseline-library"),
  file.path(repo, ".validation/final-library"), file.path(repo, ".validation/library"), .libPaths()))
library(DANDELIONdev2)
library(data.table)
library(dplyr)
root <- file.path(repo, "test_datasets_and_code/snp_level")
outdir <- file.path(repo, ".validation/results/snp_level")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
input_path <- file.path(outdir, "prepared_inputs.rds")
if (phase == "prepare") {
  burden <- fread(file.path(root, "updated_ACAT_A_Gene_Site_CrossMask_m1_m2_ENSG.txt")) %>% as.data.frame()
  snp_info <- fread(file.path(root, "2018-09-04-trans-eQTLs-cols2-4-dedupSNP.txt.gz")) %>% as.data.frame()
  gwas <- fread(file.path(root, "eBMD_Morris_GWAS_EUR_qc_passed.tsv.gz"),
    select = c("rsid", "neglog_pval"))
  candidate_gwas <- unique(gwas$rsid[gwas$neglog_pval > -log10(5e-5)])
  rm(gwas); gc()
  gencode <- gene_position_hg19 %>% distinct(gene_name, .keep_all = TRUE) %>%
    filter(!grepl("^ENSG", gene_name))
  target_genes <- burden$GENE[burden$ACAT_P_Ribs < 2.7e-6]
  target_info <- gencode[gencode$gene_name %in% target_genes, ]
  # Evaluate only the self-contained mapping function from the supplied helper.
  helper_code <- parse(file.path(root, "func_extract_gwas_mapping_gene.R"))
  selected <- vapply(helper_code, function(x) is.call(x) && identical(x[[1]], as.name("<-")) &&
    identical(x[[2]], as.name("find_snps_in_gene_windows")), logical(1))
  stopifnot(sum(selected) == 1L)
  eval(helper_code[selected])
  mapped <- find_snps_in_gene_windows(gwas_df = snp_info, flank_bp = 1e5,
    gwas_chr_col = "SNPChr", gwas_pos_col = "SNPPos", gwas_variant_id_col = "SNP",
    gencode_df = target_info, gencode_chr_col = "Chromosome", gencode_gene_col = "gene_name",
    gencode_start_col = "start", gencode_end_col = "end")
  candidate_burden <- unique(mapped$gene_to_snp$variant_id)
  env <- new.env()
  loaded <- load(file.path(root, "snp2sig_cisgene_hg19.Rdata"), envir = env)
  stopifnot(length(loaded) == 1L)
  cis <- env[[loaded]][, c("SNP", "GeneSymbol")]
  rm(env); gc()
  env <- new.env()
  loaded <- load(file.path(root, "trans-eQTL_genetype_genename.Rdata"), envir = env)
  stopifnot(length(loaded) == 1L)
  raw <- env[[loaded]]
  cat("Loaded trans object:", loaded, "dimensions:", dim(raw), "\n")
  cat("Row identifiers:", head(rownames(raw)), "\nColumn identifiers:", head(colnames(raw)), "\n")
  candidates <- intersect(rownames(raw), unique(c(candidate_gwas, candidate_burden)))
  stopifnot(length(candidates) > 0L)
  p <- t(as.matrix(raw[candidates, , drop = FALSE]))
  rm(raw, env); gc()
  args <- list(p_trans = p, periph_mode = "SNP", p_burden = burden,
    burden_gene_col = "GENE", burden_p_col = "ACAT_P_Ribs", gene_info = gene_position_hg19,
    gene_id_col = "gene_name", periph_candidates = candidates, target_fdr = 0.05,
    dist = 5e6, snp_info = snp_info, burden_threshold = 2.7e-6, n_cores = 1L,
    show_progress = FALSE, verbose = TRUE)
  saveRDS(args, input_path, compress = FALSE)
  saveRDS(cis, file.path(outdir, "cis_gene_anno.rds"))
  fwrite(data.frame(periph_cand = candidates, from_gwas = candidates %in% candidate_gwas,
    from_burden = candidates %in% candidate_burden), file.path(outdir, "candidate_sources.tsv"), sep = "\t")
  fwrite(data.frame(site = "Ribs", n_trans_genes = nrow(p), n_candidates = ncol(p),
    gwas_threshold = 5e-5, burden_threshold = 2.7e-6, distance = 5e6, target_fdr = 0.05),
    file.path(outdir, "input_summary.tsv"), sep = "\t")
  cat("Prepared", nrow(p), "genes and", ncol(p), "SNP exposures.\n")
} else if (phase %in% c("dact", "mdact", "mdact001", "baseline", "dact_smoke")) {
  args <- readRDS(input_path)
  if (phase %in% c("baseline", "dact_smoke")) {
    supplied <- fread(file.path(root, "original_results/eQTLGen-transQTL_Ribs_dandelion_fdr_0.05_GPanno_eBMDgwas.txt"))
    ids <- unique(c(head(supplied$periph_cand, 2), tail(setdiff(args$periph_candidates, supplied$periph_cand), 1)))
    args$periph_candidates <- ids
    args$p_trans <- args$p_trans[, ids, drop = FALSE]
  }
  if (startsWith(phase, "mdact")) {
    args$method <- "MDACT"
    args$n_cores <- 4L
    args$parallel_backend <- "psock"
    args$chunk_size <- length(args$periph_candidates)
    args$show_progress <- TRUE
  }
  if (phase == "mdact001") args$target_fdr <- 0.01
  started <- proc.time()[["elapsed"]]
  if (phase %in% c("dact", "mdact")) {
    # External batching limits worker memory without altering per-SNP statistics.
    workers <- if (phase == "dact") 16L else 8L
    cl <- parallel::makeCluster(workers, outfile = file.path(repo, paste0(".validation/snp-", phase, "-workers.log")))
    parts <- tryCatch({
      parallel::clusterCall(cl, function(paths, input) {
        .libPaths(paths)
        loadNamespace("DANDELIONdev2")
        assign("validation_input", readRDS(input), envir = .GlobalEnv)
        NULL
      }, .libPaths(), input_path)
      chunks <- split(args$periph_candidates, ceiling(seq_along(args$periph_candidates) / 20L))
      parallel::parLapplyLB(cl, chunks, function(ids, method) {
        a <- get("validation_input", envir = .GlobalEnv)
        a$periph_candidates <- ids
        a$p_trans <- a$p_trans[, ids, drop = FALSE]
        a$burden_threshold <- NULL
        a$verbose <- FALSE
        a$show_progress <- FALSE
        a$method <- method
        res <- do.call(DANDELIONdev2::med_gene, a)
        cat("Completed SNP exposures:", length(ids), "\n")
        res
      }, method = if (phase == "dact") "DACT" else "MDACT")
    }, finally = parallel::stopCluster(cl))
    med <- list(periph_candidate = unlist(lapply(parts, "[[", "periph_candidate"), use.names = FALSE),
      mat.sig = do.call(cbind, lapply(parts, "[[", "mat.sig")),
      mat.p = do.call(cbind, lapply(parts, "[[", "mat.p")))
    med$mat.sig <- med$mat.sig[, args$periph_candidates, drop = FALSE]
    med$mat.p <- med$mat.p[, args$periph_candidates, drop = FALSE]
    med$periph_candidate <- args$periph_candidates[args$periph_candidates %in% med$periph_candidate]
    if (phase == "mdact") {
      med$mat.p_calibrated <- do.call(cbind, lapply(parts, "[[", "mat.p_calibrated"))[, args$periph_candidates, drop = FALSE]
      med$mat.q <- do.call(cbind, lapply(parts, "[[", "mat.q"))[, args$periph_candidates, drop = FALSE]
      med$method <- "MDACT"
      med$diagnostics <- do.call(rbind, lapply(parts, "[[", "diagnostics"))
      med$diagnostics <- med$diagnostics[match(args$periph_candidates, med$diagnostics$exposure), ]
      rownames(med$diagnostics) <- NULL
    }
    calc <- calc_pair(mat_sig = med$mat.sig, mat_p = med$mat.p, mat_q = med$mat.q, p_burden = args$p_burden,
      periph_candidates = med$periph_candidate, periph_mode = "SNP",
      burden_threshold = args$burden_threshold, burden_gene_col = args$burden_gene_col,
      burden_p_col = args$burden_p_col, show_progress = FALSE, verbose = FALSE)
    fit <- list(med_result = med, calc_result = calc, med_gene = med, calc_pair = calc)
    if (phase == "mdact") {
      burden <- getFromNamespace(".normalize_p_burden", "DANDELIONdev2")(
        args$p_burden, args$burden_gene_col, args$burden_p_col)
      fit$fdr_context <- list(p_burden = burden[rownames(med$mat.p)], target_fdr = args$target_fdr, method = "MDACT")
    }
  } else fit <- do.call(dandelion, args)
  elapsed <- proc.time()[["elapsed"]] - started
  cis <- readRDS(file.path(outdir, "cis_gene_anno.rds"))
  anno <- annotation_snp(fit$calc_pair, cis_gene_anno = cis, snp_info = args$snp_info,
    gene_info = args$gene_info, gene_id_col = "gene_name", show_progress = FALSE, verbose = FALSE)
  pairs <- anno$gene_pair_annotated
  saveRDS(fit, file.path(outdir, paste0(phase, "_result.rds")))
  saveRDS(anno, file.path(outdir, paste0(phase, "_annotated.rds")))
  fwrite(pairs, file.path(outdir, paste0(phase, "_gene_pairs.tsv")), sep = "\t")
  summary <- data.frame(run = phase, target_fdr = args$target_fdr, pairs = nrow(pairs),
    DPG = length(unique(pairs$med_gene)), peripheral_SNPs = length(unique(pairs$periph_cand)),
    elapsed_seconds = elapsed)
  fwrite(summary, file.path(outdir, paste0(phase, "_summary.tsv")), sep = "\t")
  if (startsWith(phase, "mdact")) {
    fwrite(fit$med_result$diagnostics, file.path(outdir, paste0(phase, "_diagnostics.tsv")), sep = "\t")
    stopifnot(!any(fit$med_result$diagnostics$status == "failed"))
  }
  capture.output(sessionInfo(), file = file.path(outdir, paste0(phase, "_sessionInfo.txt")))
  print(summary)
} else if (phase == "compare") {
  strip_time <- function(x) {
    if (!is.list(x) || is.data.frame(x)) return(x)
    if ("timestamp" %in% names(x)) x$timestamp <- NULL
    lapply(x, strip_time)
  }
  check_equal <- function(a, b, label) {
    check <- all.equal(a, b, tolerance = 1e-12)
    if (!isTRUE(check)) stop(label, ": ", paste(check, collapse = "; "))
    cat("PASS:", label, "\n")
  }
  args <- readRDS(input_path)
  cis <- readRDS(file.path(outdir, "cis_gene_anno.rds"))
  annotate <- function(fit) annotation_snp(fit$calc_pair, cis_gene_anno = cis,
    snp_info = args$snp_info, gene_info = args$gene_info, gene_id_col = "gene_name",
    show_progress = FALSE, verbose = FALSE)
  baseline <- readRDS(file.path(outdir, "baseline_result.rds"))
  smoke <- readRDS(file.path(outdir, "dact_smoke_result.rds"))
  check_equal(strip_time(baseline), strip_time(smoke), "old/new DACT complete 3-exposure real-data smoke")
  dact <- readRDS(file.path(outdir, "dact_result.rds"))
  for (nm in c("mat.p", "mat.sig")) check_equal(
    baseline$med_result[[nm]], dact$med_result[[nm]][, colnames(baseline$med_result[[nm]]), drop = FALSE],
    paste("full DACT vs old-package smoke", nm))
  original <- fread(file.path(root, "original_results/eQTLGen-transQTL_Ribs_dandelion_fdr_0.05_GPanno_eBMDgwas.txt"),
    colClasses = c(nearest_dist_bp = "numeric")) %>%
    as.data.frame()
  actual <- readRDS(file.path(outdir, "dact_annotated.rds"))$gene_pair_annotated
  check_equal(original, actual, "full DACT annotation reproduces original SNP TSV")
  stopifnot(!"DANDELION_qvalue" %in% names(actual),
    identical(names(dact$med_result), c("periph_candidate", "mat.sig", "mat.p")))
  original_summary <- data.frame(run = "supplied_DACT", target_fdr = 0.05, pairs = nrow(original),
    DPG = length(unique(original$med_gene)), peripheral_SNPs = length(unique(original$periph_cand)),
    elapsed_seconds = NA_real_)
  rm(baseline, smoke, dact); gc()
  fit <- readRDS(file.path(outdir, "mdact_result.rds"))
  direct <- readRDS(file.path(outdir, "mdact001_result.rds"))
  stopifnot(nrow(fit$med_result$diagnostics) == length(args$periph_candidates),
    all(fit$med_result$diagnostics$status == "ok"), all(direct$med_result$diagnostics$status == "ok"))
  started <- proc.time()[["elapsed"]]
  lower <- update_fdr(fit, 0.01, show_progress = FALSE, verbose = FALSE)
  elapsed <- proc.time()[["elapsed"]] - started
  check_equal(strip_time(lower), strip_time(direct), "0.05 -> 0.01 complete result equals independent direct run")
  lower_anno <- annotate(lower)
  check_equal(strip_time(lower_anno), strip_time(annotate(direct)), "updated SNP annotations and regions equal independent direct run")
  saveRDS(lower, file.path(outdir, "mdact_updated_001_result.rds"))
  saveRDS(lower_anno, file.path(outdir, "mdact_updated_001_annotated.rds"))
  fwrite(lower_anno$gene_pair_annotated, file.path(outdir, "mdact_updated_001_gene_pairs.tsv"), sep = "\t")
  rm(direct); gc()
  higher <- update_fdr(lower, 0.05, show_progress = FALSE, verbose = FALSE)
  check_equal(strip_time(higher), strip_time(fit), "0.01 -> 0.05 restores complete original result")
  check_equal(strip_time(annotate(higher)), strip_time(annotate(fit)), "restored SNP annotation equals original")
  pairs <- annotate(fit)$gene_pair_annotated
  stopifnot(identical(setdiff(names(pairs), names(original)), "DANDELION_qvalue"),
    length(setdiff(names(original), names(pairs))) == 0L, all(pairs$DANDELION_qvalue <= 0.05))
  idx <- cbind(match(pairs$med_gene, rownames(fit$med_result$mat.p)),
    match(pairs$periph_cand, colnames(fit$med_result$mat.p)))
  check_equal(pairs$DANDELION_pval, unname(fit$med_result$mat.p[idx]), "gene_pairs reports raw joint score")
  check_equal(pairs$DANDELION_qvalue, unname(fit$med_result$mat.q[idx]), "gene_pairs reports selection q-value")
  pairs$trans_pval <- args$p_trans[cbind(match(pairs$med_gene, rownames(args$p_trans)),
    match(pairs$periph_cand, colnames(args$p_trans)))]
  fwrite(pairs, file.path(outdir, "mdact_pair_evidence.tsv"), sep = "\t")
  diagnostic <- data.frame(pairs = nrow(pairs), DPG = length(unique(pairs$med_gene)),
    both_raw_p_ge_005 = sum(pairs$trans_pval >= 0.05 & pairs$burden_pval >= 0.05),
    both_raw_p_lt_005 = sum(pairs$trans_pval < 0.05 & pairs$burden_pval < 0.05),
    update_seconds = elapsed)
  fwrite(diagnostic, file.path(outdir, "evidence_summary.tsv"), sep = "\t")
  summary <- rbindlist(c(list(original_summary), lapply(c("dact", "mdact", "mdact001"), function(nm)
    fread(file.path(outdir, paste0(nm, "_summary.tsv"))))))
  fwrite(summary, file.path(outdir, "comparison_summary.tsv"), sep = "\t")
  cat("PASS: SNP output schema and diagnostics\n")
  print(summary)
  print(diagnostic)
} else stop("Unknown phase: ", phase)
