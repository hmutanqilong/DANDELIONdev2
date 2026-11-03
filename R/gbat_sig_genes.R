#' Extract standalone GBAT significant regulator-target pairs
#' @param cor_results_list List of complete target-by-predictor P-value matrices.
#' @param gene_pos Gene coordinates with Chromosome (or chr), start and end.
#' @param cutoff P-value cutoff from [compute_qvals()]; NA means no discoveries.
#' @param gene_col Gene identifier column.
#' @param cis_exclusion_window Same-chromosome exclusion distance in bp (10 Mb).
#' @param pseudogenes Optional IDs to exclude from both regulators and targets.
#' @return A data frame with regulator_gene, regulator_chr, regulator_start,
#'   regulator_end, target_gene, target_chr, target_start, target_end and pval.
#'   This significant-only table must not be used as mediation input.
#' @export
get_sig_genes <- function(cor_results_list, gene_pos, cutoff, gene_col = "gene",
                          cis_exclusion_window = 1e7, pseudogenes = NULL) {
  info <- .gbat_gene_info(gene_pos, gene_col)
  if (length(cutoff) != 1 || !is.numeric(cutoff) ||
      (!is.na(cutoff) && (!is.finite(cutoff) || cutoff < 0 || cutoff > 1))) stop("Invalid P-value cutoff.")
  if (length(cis_exclusion_window) != 1 || !is.finite(cis_exclusion_window) ||
      cis_exclusion_window <= 0) stop("cis_exclusion_window must be positive.")
  empty <- data.frame(regulator_gene = character(), regulator_chr = character(),
    regulator_start = numeric(), regulator_end = numeric(), target_gene = character(),
    target_chr = character(), target_start = numeric(), target_end = numeric(), pval = numeric())
  if (is.na(cutoff)) return(empty)
  output <- list()
  for (dat in cor_results_list) {
    dat <- .gbat_matrix(dat, "P-values", allow_na = TRUE)
    if (any(dat < 0 | dat > 1, na.rm = TRUE)) stop("P-values must be within [0,1].")
    if (length(setdiff(c(rownames(dat), colnames(dat)), info[[gene_col]]))) stop("Missing gene coordinates.")
    targets <- info[match(rownames(dat), info[[gene_col]]), , drop = FALSE]
    for (j in seq_len(ncol(dat))) {
      gene <- colnames(dat)[j]
      if (gene %in% pseudogenes) next
      regulator <- info[match(gene, info[[gene_col]]), , drop = FALSE]
      # Interval overlap, including a target spanning the whole exclusion window.
      nearby <- targets$chr == regulator$chr &
        targets$start < regulator$end + cis_exclusion_window &
        targets$end > regulator$start - cis_exclusion_window
      selected <- which(is.finite(dat[, j]) & dat[, j] <= cutoff & !nearby &
                        !targets[[gene_col]] %in% pseudogenes)
      if (!length(selected)) next
      output[[length(output) + 1L]] <- data.frame(
        regulator_gene = gene, regulator_chr = regulator$chr,
        regulator_start = regulator$start, regulator_end = regulator$end,
        target_gene = targets[[gene_col]][selected], target_chr = targets$chr[selected],
        target_start = targets$start[selected], target_end = targets$end[selected], pval = dat[selected, j])
    }
  }
  if (!length(output)) return(empty)
  result <- output %>% dplyr::bind_rows()
  order <- order(match(result$regulator_chr, c(paste0("chr", 1:22), "chrX", "chrY", "chrM")),
                 result$regulator_start)
  result <- as.data.frame(result[order, , drop = FALSE])
  rownames(result) <- NULL
  result
}
