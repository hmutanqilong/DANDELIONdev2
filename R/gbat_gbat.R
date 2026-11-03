#' Run stage 1 of DANDELION: GBAT trans-association testing
#'
#' Runs the GBAT implementation by Jinghui Li, adapted for independent stages.
#' Computes complete trans P-value matrices and QC; does not run mediation or
#' preselect significant trans pairs. Use [as_dandelion_input()] and then
#' [dandelion()] for stage 2. Existing output results are not silently reused.
#'
#' @param expr Normalized expression (samples by genes), or raw counts
#'   (genes by samples) when normalize = TRUE.
#' @param gene_info Gene intervals with gene_col, Chromosome (or chr), start,
#'   end, and tss or strand. Raw counts also require positive exon length.
#' @param covariates Named samples-by-covariates matrix, aligned by sample ID.
#' @param genotype_dir Directory containing chromosome PLINK BED/BIM/FAM files.
#' @param output_dir Directory for GBAT results; must not contain prior GBAT outputs.
#' @param gene_col Gene identifier column in gene_info.
#' @param bfile_pattern PLINK file prefix pattern containing `{chr}`.
#' @param plink_path PLINK 1.9 executable.
#' @param plink_samples Optional FID/IID keep file.
#' @param num_sv Number of SVA variables; zero explicitly disables SVA.
#' @param cis_window Cis SNP prediction window around TSS, in bp.
#' @param chromosomes Chromosome numbers to process.
#' @param normalize Whether expr contains raw counts.
#' @param min_cpm Minimum CPM when normalizing counts.
#' @param min_sample_frac Required sample fraction for count filtering.
#' @param pseudogenes Optional IDs excluded from predictors and targets.
#' @param verbose Print progress.
#' @param genome_build Optional declared annotation genome build.
#' @param genotype_build Optional declared genotype genome build; mismatches error.
#' @return A list of expr, gene_info, svs, blup_results, p_trans (a named list
#'   of complete target-by-predictor matrices), h2g, pearson_r, diagnostics,
#'   and parameters. The same object is saved as gbat_result.rds.
#' @export
run_gbat <- function(expr, gene_info, covariates = NULL, genotype_dir, output_dir,
                     gene_col = "gene", bfile_pattern = "chr{chr}_QCed", plink_path = "plink",
                     plink_samples = NULL, num_sv = 20, cis_window = 1e5, chromosomes = 1:22,
                     normalize = FALSE, min_cpm = 0.5, min_sample_frac = 0.5,
                     pseudogenes = NULL, verbose = TRUE, genome_build = NULL, genotype_build = NULL) {
  info <- .gbat_gene_info(gene_info, gene_col, require_tss = TRUE)
  declared <- attr(info, "genome_build")
  builds <- c(genome_build, genotype_build, declared)
  if (length(unique(builds)) > 1L) stop("Genome build mismatch between annotation and genotypes.")
  if (is.null(genome_build) && length(builds)) genome_build <- builds[1]
  if (length(normalize) != 1 || is.na(normalize) || !is.logical(normalize)) stop("normalize must be TRUE or FALSE.")
  if (!length(chromosomes) || anyNA(chromosomes) || anyDuplicated(chromosomes) ||
      any(!grepl("^[0-9]+$", as.character(chromosomes)))) stop("Supply unique chromosome numbers.")
  .gbat_matrix(expr, "expr")
  ids <- if (normalize) rownames(expr) else colnames(expr)
  if (length(setdiff(ids, info[[gene_col]]))) stop("Expression genes are missing from gene_info.")
  if (!is.null(pseudogenes)) {
    keep <- !ids %in% pseudogenes
    expr <- if (normalize) expr[keep, , drop = FALSE] else expr[, keep, drop = FALSE]
    ids <- ids[keep]
  }
  if (!length(ids)) stop("No expression genes remain.")
  info <- info[match(ids, info[[gene_col]]), , drop = FALSE]
  if (normalize) {
    norm <- normalize_counts(expr, info, min_cpm, min_sample_frac, gene_col)
    expr <- norm$expr
    info <- norm$gene_info
  }
  .gbat_num_sv(num_sv, expr)
  covariates <- .gbat_align_samples(covariates, rownames(expr), "covariates")
  if (length(cis_window) != 1 || !is.finite(cis_window) || cis_window <= 0) stop("cis_window must be positive.")
  if (!dir.exists(genotype_dir)) stop("genotype_dir does not exist.")
  if (!file.exists(plink_path) && !nzchar(Sys.which(plink_path))) stop("PLINK executable was not found.")
  for (chr in chromosomes) {
    matches <- Sys.glob(file.path(genotype_dir, paste0(gsub("{chr}", chr, bfile_pattern, fixed = TRUE), ".bim")))
    if (length(matches) != 1 || !all(file.exists(paste0(sub("[.]bim$", "", matches), c(".bed", ".bim", ".fam"))))) {
      stop("Expected exactly one complete BED/BIM/FAM set for chromosome ", chr, ".")
    }
  }
  if (dir.exists(output_dir) &&
      length(list.files(output_dir, "^(gbat_result[.]rds|sva[.]txt|cor_chr.*[.]txt)$"))) {
    stop("output_dir contains existing GBAT results; use a new directory or import the existing results.")
  }
  if (!dir.exists(output_dir) && !dir.create(output_dir, recursive = TRUE)) stop("Cannot create output_dir.")
  if (verbose) message("[GBAT] Estimating surrogate variables.")
  svs <- compute_svs(expr, num_sv)
  utils::write.table(svs, file.path(output_dir, "sva.txt"), quote = FALSE, sep = "\t")
  attr(info, "genome_build") <- genome_build
  blups <- pvals <- h2g <- pearson <- list()
  diagnostics <- list()
  for (chr in chromosomes) {
    key <- as.character(chr)
    if (verbose) message("[GBAT] Chromosome ", key, ": cvBLUP and trans tests.")
    fit <- run_cvblup(chr, info, genotype_dir, expr, gene_col, bfile_pattern, svs,
                     covariates, plink_path, plink_samples, output_dir, cis_window)
    pr <- compute_pearson_r(fit$blup, expr)
    p <- compute_trans_pvals(expr, fit$blup, pr, num_sv)
    blups[[key]] <- fit$blup
    h2g[[key]] <- fit$h2g
    pearson[[key]] <- pr
    pvals[[key]] <- p
    diagnostics[[key]] <- dplyr::bind_rows(fit$diagnostics, attr(p, "diagnostics"))
    utils::write.table(fit$h2g, file.path(output_dir, paste0("chr", key, "_h2g.txt")),
                       sep = "\t", quote = FALSE, row.names = FALSE)
    utils::write.table(pr, file.path(output_dir, paste0("pearsonR_chr", key, ".txt")),
                       sep = "\t", quote = FALSE, row.names = FALSE)
    utils::write.table(p, file.path(output_dir, paste0("cor_chr", key, ".txt")),
                       sep = "\t", quote = FALSE, col.names = NA)
    pooled <- aggregate_pvals(list(p), list(fit$h2g), info, chr, gene_col)
    utils::write.table(pooled, file.path(output_dir, paste0("chr", key, "_allp_h2g_filtered_interchrom.txt")),
                       quote = FALSE, row.names = FALSE, col.names = FALSE)
  }
  result <- list(expr = expr, gene_info = info, svs = svs, blup_results = blups,
    p_trans = pvals, h2g = h2g, pearson_r = pearson,
    diagnostics = dplyr::bind_rows(diagnostics),
    parameters = list(gene_col = gene_col, chromosomes = chromosomes, cis_window = cis_window,
      num_sv = num_sv, num_sv_effective = ncol(svs), normalize = normalize, min_cpm = min_cpm, min_sample_frac = min_sample_frac,
      pseudogenes = pseudogenes, genome_build = genome_build, genotype_build = genotype_build,
      bfile_pattern = bfile_pattern, upstream_commit = "a7411d8a5fc1cb2a611446e33eaa37fee6f698f6"))
  saveRDS(result, file.path(output_dir, "gbat_result.rds"))
  utils::write.table(result$diagnostics, file.path(output_dir, "diagnostics.tsv"),
                     sep = "\t", quote = TRUE, row.names = FALSE)
  result
}
