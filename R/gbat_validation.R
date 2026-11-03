# Input contracts shared by GBAT stages; mediation keeps its existing validators.
.gbat_ids <- function(ids, what) {
  if (is.null(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
    stop(what, " must have non-empty, unique IDs.", call. = FALSE)
  }
}

.gbat_matrix <- function(x, what, allow_na = FALSE) {
  if (!is.matrix(x) || !is.numeric(x)) stop(what, " must be a numeric matrix.")
  .gbat_ids(rownames(x), paste0(what, " rows"))
  if (ncol(x)) .gbat_ids(colnames(x), paste0(what, " columns"))
  if (any(is.infinite(x)) || (!allow_na && anyNA(x))) stop(what, " contains non-finite values.")
  x
}

.gbat_align_samples <- function(x, ids, what) {
  if (is.null(x)) return(NULL)
  x <- .gbat_matrix(as.matrix(x), what)
  if (!setequal(rownames(x), ids)) stop(what, " sample IDs must match expression exactly.")
  x[match(ids, rownames(x)), , drop = FALSE]
}

.gbat_gene_info <- function(gene_info, gene_col, require_tss = FALSE) {
  if (!is.data.frame(gene_info) || !all(c(gene_col, "start", "end") %in% names(gene_info))) {
    stop("gene_info requires the gene ID column, start and end.")
  }
  info <- as.data.frame(gene_info)
  info[[gene_col]] <- as.character(info[[gene_col]])
  .gbat_ids(info[[gene_col]], "gene_info")
  chrom <- function(x) paste0("chr", sub("^chr", "", as.character(x), ignore.case = TRUE))
  if (!any(c("Chromosome", "chr") %in% names(info))) stop("gene_info requires Chromosome (or chr).")
  if (all(c("Chromosome", "chr") %in% names(info)) &&
      !identical(chrom(info$Chromosome), chrom(info$chr))) stop("Conflicting Chromosome and chr columns.")
  ch <- if ("Chromosome" %in% names(info)) info$Chromosome else info$chr
  if (anyNA(ch) || any(!nzchar(as.character(ch)))) stop("Missing gene chromosomes.")
  info$Chromosome <- chrom(ch)
  info$chr <- info$Chromosome
  if (!is.numeric(info$start) || !is.numeric(info$end) ||
      any(!is.finite(info$start) | !is.finite(info$end) | info$start < 1 | info$end < info$start)) {
    stop("gene_info must have finite 1-based start <= end coordinates.")
  }
  if (require_tss) {
    if (!"tss" %in% names(info)) {
      if (!"strand" %in% names(info) || anyNA(info$strand) ||
          any(!info$strand %in% c("+", "-"))) stop("Supply tss or strand (+/-) to define GBAT prediction windows.")
      info$tss <- ifelse(info$strand == "+", info$start, info$end)
    }
    if (!is.numeric(info$tss) || any(!is.finite(info$tss) | info$tss < info$start | info$tss > info$end)) {
      stop("tss must be finite and within the gene interval.")
    }
  }
  attr(info, "genome_build") <- attr(gene_info, "genome_build")
  info
}

.gbat_require <- function(packages) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("This GBAT stage requires: ", paste(missing, collapse = ", "), ".")
}

.gbat_num_sv <- function(num_sv, expr) {
  limit <- min(nrow(expr) - 2L, ncol(expr) - 1L)
  if (length(num_sv) != 1 || !is.finite(num_sv) || num_sv < 0 ||
      num_sv != as.integer(num_sv) || num_sv > limit) {
    stop("num_sv must be an integer between 0 and ", limit, ".")
  }
}

.gbat_failure <- function(gene, stage, message) {
  warning("GBAT ", stage, " failed for ", gene, ": ", message, call. = FALSE)
  data.frame(gene = gene, stage = stage, status = "failed", message = message)
}
