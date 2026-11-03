#' Convert complete GBAT results to mediation inputs
#'
#' Aligns complete target-by-regulator matrices by gene ID and applies predictor
#' QC (finite h2g between zero and one, Pearson R > 0.1). It never filters by trans or burden
#' significance, and never runs mediation. Missing tests remain NA.
#'
#' @param x A [run_gbat()] result, a named list of complete P-value matrices,
#'   or a GBAT output directory. Significant-pair tables are not accepted.
#' @param gene_info Gene intervals, with Chromosome (or chr), start, end and
#'   the column named by gene_id_col. Inferred from run_gbat results when omitted.
#' @param gene_id_col Gene identifier column. Inferred from run_gbat results.
#' @param h2g Data frame (or list of frames) with gene_id_col and h2g.
#' @param pearson_r Data frame (or list of frames) with gene and pearsonR.
#' @return A list containing p_trans, gene_info, gene_id_col,
#'   periph_candidates, periph_mode = "GENE", and an audit table.
#'   Pass these explicitly to [dandelion()] along with p_burden.
#' @importFrom dplyr %>%
#' @export
as_dandelion_input <- function(x, gene_info = NULL, gene_id_col = NULL, h2g = NULL, pearson_r = NULL) {
  if (is.character(x) && length(x) == 1L) {
    if (!dir.exists(x)) stop("GBAT output directory does not exist.")
    saved <- file.path(x, "gbat_result.rds")
    if (file.exists(saved)) {
      x <- readRDS(saved)
    } else {
      files <- list.files(x, "^cor_chr.+[.]txt$", full.names = TRUE)
      if (!length(files)) stop("No complete cor_chr*.txt matrices found.")
      chromosomes <- sub("^cor_chr(.*)[.]txt$", "\\1", basename(files))
      read_qc <- function(prefix, suffix) {
        paths <- file.path(x, paste0(prefix, chromosomes, suffix))
        if (!all(file.exists(paths))) stop("Missing GBAT QC files: ", paste(basename(paths[!file.exists(paths)]), collapse = ", "))
        lapply(paths, utils::read.table, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
      }
      if (is.null(h2g)) h2g <- read_qc("chr", "_h2g.txt")
      if (is.null(pearson_r)) pearson_r <- read_qc("pearsonR_chr", ".txt")
      x <- setNames(lapply(files, function(f) as.matrix(utils::read.table(f, header = TRUE,
        row.names = 1, check.names = FALSE))), chromosomes)
    }
  }
  result <- is.list(x) && "p_trans" %in% names(x)
  if (result) {
    if (is.null(gene_info)) gene_info <- x$gene_info
    if (is.null(gene_id_col)) gene_id_col <- x$parameters$gene_col
    if (is.null(h2g)) h2g <- x$h2g
    if (is.null(pearson_r)) pearson_r <- x$pearson_r
    build <- x$parameters$genome_build
    declared <- attr(gene_info, "genome_build")
    if (!is.null(build) && !is.null(declared) && !identical(build, declared)) stop("Genome build mismatch.")
    matrices <- x$p_trans
  } else {
    matrices <- x
  }
  if (is.null(gene_id_col) || length(gene_id_col) != 1L) stop("Supply gene_id_col.")
  info <- .gbat_gene_info(gene_info, gene_id_col)
  if (is.null(h2g) || is.null(pearson_r)) stop("Both h2g and pearson_r QC tables are required.")
  h2g <- if (is.data.frame(h2g)) h2g else dplyr::bind_rows(h2g)
  pearson_r <- if (is.data.frame(pearson_r)) pearson_r else dplyr::bind_rows(pearson_r)
  if (!all(c(gene_id_col, "h2g") %in% names(h2g)) ||
      !all(c("gene", "pearsonR") %in% names(pearson_r))) stop("Missing columns in GBAT QC tables.")
  .gbat_ids(as.character(h2g[[gene_id_col]]), "h2g QC")
  .gbat_ids(as.character(pearson_r$gene), "Pearson QC")
  if (!is.numeric(h2g$h2g) || !is.numeric(pearson_r$pearsonR)) stop("GBAT QC values must be numeric.")
  if (!is.list(matrices) || is.data.frame(matrices) || !length(matrices)) {
    stop("x must contain a list of complete P-value matrices.")
  }
  matrices <- lapply(matrices, function(p) {
    p <- .gbat_matrix(p, "P-values", allow_na = TRUE)
    if (any(p < 0 | p > 1, na.rm = TRUE)) stop("P-values must be within [0,1].")
    p
  })
  targets <- unique(unlist(lapply(matrices, rownames), use.names = FALSE))
  predictors <- unlist(lapply(matrices, colnames), use.names = FALSE)
  if (anyDuplicated(predictors)) stop("Duplicate predictor columns across GBAT matrices.")
  if (length(setdiff(c(targets, predictors), info[[gene_id_col]]))) stop("gene_info is missing matrix gene IDs.")
  if (length(setdiff(predictors, h2g[[gene_id_col]])) || length(setdiff(predictors, pearson_r$gene))) {
    stop("Missing QC records for predictor columns.")
  }
  h2 <- h2g$h2g[match(predictors, h2g[[gene_id_col]])]
  pr <- pearson_r$pearsonR[match(predictors, pearson_r$gene)]
  status <- rep("retained", length(predictors))
  status[!is.finite(h2) | h2 < 0 | h2 > 1] <- "invalid_h2g"
  status[status == "retained" & (!is.finite(pr) | pr <= 0.1)] <- "low_pearson_r"
  observed <- unlist(lapply(matrices, function(p) colSums(is.finite(p))), use.names = FALSE)
  status[status == "retained" & observed == 0] <- "no_valid_tests"
  keep <- predictors[status == "retained"]
  p <- matrix(NA_real_, length(targets), length(keep), dimnames = list(targets, keep))
  for (block in matrices) {
    cols <- intersect(colnames(block), keep)
    p[match(rownames(block), targets), match(cols, keep)] <- block[, cols, drop = FALSE]
  }
  audit <- data.frame(gene = predictors, h2g = h2, pearsonR = pr, n_tested = observed, status = status)
  list(p_trans = p, gene_info = info, gene_id_col = gene_id_col,
       periph_candidates = keep, periph_mode = "GENE", audit = audit)
}
