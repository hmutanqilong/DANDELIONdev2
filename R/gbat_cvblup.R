#' Predict cis-genetic expression with cross-validated BLUP
#'
#' Fits the upstream GBAT model, with explicit convergence diagnostics.
#' Failed fits are NA, never replaced with a fixed heritability.
#' @param chr Chromosome number.
#' @param gene_pos Gene intervals with gene_col, Chromosome (or chr), start,
#'   end, and tss or strand.
#' @param genotype_dir Directory of PLINK BED/BIM/FAM files.
#' @param expr Normalized expression matrix, samples by genes.
#' @param gene_col Gene identifier column.
#' @param bfile_pattern File prefix pattern with a literal `{chr}` placeholder.
#' @param svs Sample-named surrogate variable matrix, or NULL/NA for none.
#' @param covariates Sample-named covariate matrix, or NULL.
#' @param plink_path Path to PLINK 1.9.
#' @param plink_samples Optional FID/IID keep file. Expression samples must be included.
#' @param work_dir Existing directory for temporary PLINK files.
#' @param cis_window Prediction window around TSS in bp.
#' @return A list with named blup matrix, h2g table and per-gene diagnostics.
#' @export
run_cvblup <- function(chr, gene_pos, genotype_dir, expr, gene_col = "gene",
                       bfile_pattern = "chr{chr}_QCed", svs = NULL, covariates = NULL,
                       plink_path = "plink", plink_samples = NULL, work_dir = tempdir(), cis_window = 1e5) {
  expr <- .gbat_matrix(expr, "expr")
  info <- .gbat_gene_info(gene_pos, gene_col, require_tss = TRUE)
  if (length(chr) != 1 || is.na(chr) || !grepl("^[0-9]+$", as.character(chr))) stop("chr must be a single chromosome number.")
  if (length(cis_window) != 1 || !is.finite(cis_window) || cis_window <= 0) stop("cis_window must be positive.")
  if (!dir.exists(work_dir)) stop("work_dir must exist.")
  if (!file.exists(plink_path)) plink_path <- Sys.which(plink_path)
  if (!nzchar(plink_path)) stop("PLINK executable was not found.")
  plink_path <- normalizePath(plink_path, winslash = "/", mustWork = TRUE)
  resolved <- gsub("{chr}", as.character(chr), bfile_pattern, fixed = TRUE)
  matches <- Sys.glob(file.path(genotype_dir, paste0(resolved, ".bim")))
  if (length(matches) != 1L) stop("Expected exactly one PLINK bfile for chromosome ", chr, "; found ", length(matches), ".")
  bfile <- sub("[.]bim$", "", matches)
  if (!all(file.exists(paste0(bfile, c(".bed", ".bim", ".fam"))))) stop("Incomplete PLINK BED/BIM/FAM set.")
  fam <- utils::read.table(paste0(bfile, ".fam"), colClasses = "character", stringsAsFactors = FALSE)
  if (ncol(fam) != 6) stop("Invalid PLINK FAM file.")
  .gbat_ids(fam[[2]], "PLINK IID")
  if (!is.null(plink_samples)) {
    keep <- utils::read.table(plink_samples, colClasses = "character", stringsAsFactors = FALSE)
    if (ncol(keep) != 2) stop("plink_samples must contain FID IID.")
    .gbat_ids(keep[[2]], "keep IID")
    idx <- match(keep[[2]], fam[[2]])
    if (anyNA(idx) || any(keep[[1]] != fam[[1]][idx])) stop("Keep FID/IID records do not match FAM.")
    fam <- fam[idx, , drop = FALSE]
  }
  idx <- match(rownames(expr), fam[[2]])
  if (anyNA(idx)) stop("Expression samples are missing from PLINK FID/IID records.")
  fam <- fam[idx, , drop = FALSE]
  covariates <- .gbat_align_samples(covariates, rownames(expr), "covariates")
  if (length(svs) == 1 && is.na(svs)) svs <- NULL
  svs <- .gbat_align_samples(svs, rownames(expr), "svs")
  X <- cbind(covariates, svs)
  if (!is.null(X) && ncol(X)) {
    if (any(apply(X, 2, stats::sd) == 0)) stop("Covariates/SVs contain a constant column.")
    X <- scale(X)
    if (qr(cbind(1, X))$rank != ncol(X) + 1L || nrow(X) <= ncol(X) + 2L) {
      stop("Covariates/SVs are rank deficient or leave insufficient residual degrees of freedom.")
    }
  } else {
    X <- NULL
  }
  map <- utils::read.table(matches, stringsAsFactors = FALSE)
  if (ncol(map) != 6 || !is.numeric(map[[4]]) || any(!is.finite(map[[4]]))) stop("Invalid PLINK BIM file.")
  if (any(sub("^chr", "", as.character(map[[1]])) != as.character(chr))) stop("BIM contains unexpected chromosomes.")
  genes <- info[info$chr == paste0("chr", chr) & info[[gene_col]] %in% colnames(expr), , drop = FALSE]
  blup <- matrix(NA_real_, nrow(expr), nrow(genes), dimnames = list(rownames(expr), genes[[gene_col]]))
  h2g <- data.frame(gene = genes[[gene_col]], h2g = rep(NA_real_, nrow(genes)),
                    converged = rep(FALSE, nrow(genes)))
  names(h2g)[1] <- gene_col
  diagnostics <- vector("list", nrow(genes))
  # A unique directory prevents stale PED reuse and collisions between jobs.
  scratch <- tempfile(paste0("gbat_chr", chr, "_"), tmpdir = work_dir)
  dir.create(scratch)
  on.exit(unlink(scratch, recursive = TRUE), add = TRUE)
  keep_file <- file.path(scratch, "samples.txt")
  utils::write.table(fam[, 1:2], keep_file, quote = FALSE, row.names = FALSE, col.names = FALSE)
  for (i in seq_len(nrow(genes))) {
    gene <- genes[[gene_col]][i]
    cis <- which(map[[4]] > max(0, genes$tss[i] - cis_window) & map[[4]] < genes$tss[i] + cis_window)
    if (!length(cis)) {
      diagnostics[[i]] <- data.frame(gene = gene, stage = "cvblup", status = "skipped", message = "No cis SNPs.")
      next
    }
    prefix <- file.path(scratch, paste0("gene", i))
    extract <- paste0(prefix, "_snps.txt")
    utils::write.table(map[cis, c(1, 4, 4, 4)], extract, quote = FALSE, row.names = FALSE, col.names = FALSE)
    args <- c("--bfile", shQuote(bfile), "--extract", shQuote(extract), "--range",
              "--recode12", "--keep", shQuote(keep_file), "--out", shQuote(prefix))
    status <- system2(plink_path, args, stdout = paste0(prefix, ".stdout"), stderr = paste0(prefix, ".stderr"))
    if (status != 0L || !all(file.exists(paste0(prefix, c(".ped", ".map"))))) {
      details <- paste(utils::tail(readLines(paste0(prefix, ".stderr"), warn = FALSE), 8), collapse = " ")
      stop("PLINK failed for ", gene, " (exit ", status, "). ", details)
    }
    ped <- .read_plink_ped(paste0(prefix, ".ped"), paste0(prefix, ".map"))
    .gbat_ids(as.character(ped$fam[[2]]), "PED IID")
    order <- match(rownames(expr), as.character(ped$fam[[2]]))
    if (anyNA(order) || any(as.character(ped$fam[[1]][order]) != fam[[1]])) stop("PED output FID/IID does not match expression samples.")
    W <- .normalize_genotypes(ped$W[order, , drop = FALSE])
    fit <- tryCatch({
      if (!ncol(W)) stop("No usable cis SNPs.")
      K <- tcrossprod(W) / ncol(W)
      estimate <- aiML(A = list(K), y = expr[, gene], Var = c(0.5, 0.5))
      h2 <- as.numeric(estimate$h2)
      if (!isTRUE(estimate$converged)) stop("Variance estimation did not converge.")
      if (length(h2) != 1 || !is.finite(h2) || h2 < 0 || h2 > 1 ||
          any(!is.finite(estimate$vc) | estimate$vc < 0)) stop("Invalid fitted variance components.")
      prediction <- .getBlups(y = expr[, gene], X = X, Z = W, h2 = h2)$gBlupLoo
      if (length(prediction) != nrow(expr) || any(!is.finite(prediction))) stop("Non-finite BLUP prediction.")
      list(h2 = h2, prediction = prediction)
    }, error = identity)
    if (inherits(fit, "error")) {
      diagnostics[[i]] <- .gbat_failure(gene, "cvblup", conditionMessage(fit))
    } else {
      blup[, i] <- fit$prediction
      h2g$h2g[i] <- fit$h2
      h2g$converged[i] <- TRUE
      diagnostics[[i]] <- data.frame(gene = gene, stage = "cvblup", status = "ok", message = "")
    }
  }
  list(blup = blup, h2g = h2g, diagnostics = dplyr::bind_rows(diagnostics))
}
