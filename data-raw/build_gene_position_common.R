normalize_chr <- function(x) {
  x <- trimws(as.character(x))
  x <- sub("^chr", "", x, ignore.case = TRUE)
  paste0("chr", x)
}

strip_ensembl_version <- function(x) {
  x <- trimws(as.character(x))
  x <- sub("(_[0-9]+)$", "", x)
  x <- sub("\\.[0-9]+$", "", x)
  x
}

extract_gene_type <- function(mcols_df) {
  if ("gene_type" %in% colnames(mcols_df)) return(as.character(mcols_df$gene_type))
  if ("gene_biotype" %in% colnames(mcols_df)) return(as.character(mcols_df$gene_biotype))
  rep(NA_character_, nrow(mcols_df))
}

check_required_namespaces <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))]
  if (length(missing) > 0L) {
    stop(
      sprintf(
        "Missing required packages for gene position generation: %s",
        paste(missing, collapse = ", ")
      ),
      call. = FALSE
    )
  }
}

get_script_dir <- function() {
  frames <- sys.frames()
  ofiles <- vapply(
    frames,
    function(x) {
      if (!is.null(x$ofile)) as.character(x$ofile) else NA_character_
    },
    character(1)
  )
  ofiles <- ofiles[!is.na(ofiles) & nzchar(ofiles)]
  if (length(ofiles) > 0L) {
    return(dirname(normalizePath(ofiles[length(ofiles)], mustWork = TRUE)))
  }
  normalizePath(getwd(), mustWork = TRUE)
}

build_gene_position_table <- function(gtf_path, build = c("hg19", "hg38")) {
  build <- match.arg(build)
  stopifnot(file.exists(gtf_path))

  check_required_namespaces(c("rtracklayer", "S4Vectors", "BiocGenerics", "GenomicRanges"))

  gr <- rtracklayer::import(gtf_path)
  gr <- gr[as.character(S4Vectors::mcols(gr)$type) == "gene"]
  n_raw_gene <- length(gr)

  meta <- as.data.frame(S4Vectors::mcols(gr), stringsAsFactors = FALSE)
  out <- data.frame(
    Chromosome = normalize_chr(as.character(GenomicRanges::seqnames(gr))),
    start = as.integer(BiocGenerics::start(gr)),
    end = as.integer(BiocGenerics::end(gr)),
    gene_ID = strip_ensembl_version(meta$gene_id),
    gene_name = trimws(as.character(meta$gene_name)),
    type = trimws(extract_gene_type(meta)),
    strand = as.character(BiocGenerics::strand(gr)),
    stringsAsFactors = FALSE
  )

  message(sprintf("Imported %d gene records from GTF for %s.", n_raw_gene, build))

  keep_chr <- out$Chromosome %in% paste0("chr", 1:22)
  out <- out[keep_chr, , drop = FALSE]
  message(sprintf("After autosome filter: %d rows retained.", nrow(out)))

  keep_type <- if (build == "hg19") {
    out$type %in% c("protein_coding", "lincRNA")
  } else {
    out$type %in% c("protein_coding", "lncRNA")
  }
  out <- out[keep_type, , drop = FALSE]
  message(sprintf("After gene type filter: %d rows retained.", nrow(out)))

  keep_id <- !is.na(out$gene_ID) & nzchar(out$gene_ID)
  keep_name <- !is.na(out$gene_name) & nzchar(out$gene_name)
  keep_coord <- !is.na(out$start) & !is.na(out$end) & out$start <= out$end
  out <- out[keep_id & keep_name & keep_coord, , drop = FALSE]
  message(sprintf("After ID/name/coordinate filter: %d rows retained.", nrow(out)))

  out <- out[order(out$Chromosome, out$start, out$end, out$gene_ID), , drop = FALSE]

  dup <- duplicated(out$gene_ID)
  if (any(dup)) {
    message(sprintf("Dropping %d duplicated gene_ID rows after version stripping.", sum(dup)))
    message(sprintf("Example duplicated gene_IDs: %s", paste(utils::head(unique(out$gene_ID[dup]), 5), collapse = ", ")))
    out <- out[!dup, , drop = FALSE]
  } else {
    message("No duplicated gene_ID rows after version stripping.")
  }

  rownames(out) <- NULL
  if (any(is.na(out$gene_ID) | !nzchar(out$gene_ID))) {
    stop(sprintf("Invalid gene_ID values remain after normalization for %s.", build), call. = FALSE)
  }
  if (anyDuplicated(out$gene_ID) > 0L) {
    stop(sprintf("Duplicated gene_ID values remain after normalization for %s.", build), call. = FALSE)
  }
  message(sprintf("Final retained rows for %s: %d.", build, nrow(out)))
  out
}

download_gencode_gtf <- function(url, destfile, overwrite = FALSE) {
  dir.create(dirname(destfile), recursive = TRUE, showWarnings = FALSE)
  if (!file.exists(destfile) || isTRUE(overwrite)) {
    message(sprintf("Downloading: %s", url))
    utils::download.file(url = url, destfile = destfile, mode = "wb", quiet = FALSE)
  } else {
    message(sprintf("Using cached file: %s", destfile))
  }
  destfile
}

save_gene_position_object <- function(obj, object_name, package_root, subdir = "data") {
  target_dir <- file.path(package_root, subdir)
  dir.create(target_dir, recursive = TRUE, showWarnings = FALSE)
  assign(object_name, obj, envir = environment())
  save(
    list = object_name,
    file = file.path(target_dir, sprintf("%s.rda", object_name)),
    compress = "xz"
  )
  invisible(file.path(target_dir, sprintf("%s.rda", object_name)))
}
