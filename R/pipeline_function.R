#' Annotate SNP-mode pair results
#'
#' `annotation_snp()` adds SNP-centered annotations to the pair-level results
#' produced by `calc_pair_snp()` or `calc_pair()` in SNP mode.
#'
#' @details
#' `annotation_snp()` annotates peripheral SNPs using two complementary
#' strategies. When `cis_gene_anno` is provided, the function first assigns
#' cis-gene annotations based on the supplied SNP-to-gene mapping. SNPs without
#' a usable cis-gene annotation are then passed to a nearest-transcription-start
#' site fallback step.
#'
#' The function also generates an annotated non-redundant pair table and
#' performs locus collapsing based on `loci_window`, allowing nearby peripheral
#' annotations to be summarized into broader genomic loci. If
#' `cis_gene_anno = NULL`, the function skips cis-gene annotation and uses
#' nearest-TSS annotation directly for all SNPs.
#'
#' @section Pair statistics and regions:
#' Annotation preserves `DANDELION_pval` and any `DANDELION_qvalue` supplied
#' in the pair tables. For MDACT, these are the uncalibrated joint score and
#' per-exposure q-value, respectively; annotation does not recalculate them.
#' `region` groups peripheral gene intervals using `loci_window` and retains
#' sorted, unique labels separated by `|`. In SNP mode, the intervals belong
#' to the annotated peripheral genes. Saved pair results can be re-annotated
#' to apply the region rule without rerunning the statistical analysis.
#'
#' @param calc_result A result list returned by `calc_pair_snp()` or
#'   `calc_pair()` in SNP mode.
#' @param cis_gene_anno A data frame containing SNP-to-cis-gene annotations. It
#'   must include `SNP` and `GeneSymbol`. If `NULL`, the function skips
#'   cis-gene annotation and uses nearest-TSS annotation directly.
#' @param snp_info A data frame containing SNP identifiers and genomic
#'   positions. It is used to match `periph_candidates` to genomic coordinates
#'   and to support nearest-TSS annotation. At minimum, it must contain `SNP`,
#'   `SNPChr`, and `SNPPos`. The `SNPChr` column should encode chromosome labels
#'   and may be provided either with or without the `chr` prefix; values are
#'   normalized internally to `chr` format.
#' @param gene_info A data frame containing genomic coordinates and identifiers
#'   for candidate genes. It is used to map nearest genes and to support
#'   locus-level annotation.
#' @param gene_id_col The column name in `gene_info` used as the primary gene
#'   identifier for annotation output.
#' @param loci_window Maximum gap, in base pairs, between peripheral gene
#'   intervals merged into the same region on a chromosome. The default is
#'   `5e5` (500 kb), inclusive. Merging extends the region's rightmost end,
#'   so chains of nearby genes may span more than this distance. Region labels
#'   retain sorted, unique gene identifiers joined by `|`.

#' @param show_progress Logical; whether to display progress information during
#'   nearest-TSS annotation and locus collapsing.
#' @param verbose Logical; whether to print informative runtime messages.
#' @param ... Unused arguments. Legacy aliases are no longer supported and now error when supplied.
#'
#' @return The input `calc_result` augmented with the following components:
#' - `pairs_annotated`: the SNP-mode pair table with peripheral annotations
#'   added.
#' - `gene_pair_annotated`: a non-redundant annotated pair table used for
#'   downstream summarization and chain analysis.
#' - `unresolved_rsid`: a character vector of SNPs that remain unresolved after
#'   nearest-TSS annotation.
#'
#' The annotated pair tables may include the following additional columns:
#' - `periph_anno`: the assigned peripheral annotation for the SNP.
#' - `cis_gene_all`: all cis-gene annotations associated with the SNP, collapsed
#'   into a single string when multiple mappings exist.
#' - `cis_gene_n`: the number of distinct cis-gene annotations assigned to the
#'   SNP.
#' - `nearest_dist_bp`: the distance, in base pairs, to the nearest TSS used in
#'   fallback annotation.
#' - `anno_type`: the annotation type, typically `cis_eqtl`, `nearest_tss`, or
#'   `unresolved`.
#'
#' @examples
#' \dontrun{
#' data(toy_snp_example, package = "DANDELIONdev2")
#' data(gene_position_hg19, package = "DANDELIONdev2")
#'
#' step1_snp <- med_gene(
#'   p_trans = toy_snp_example$p_trans,
#'   p_burden = toy_snp_example$p_burden,
#'   burden_gene_col = "gene_name",
#'   burden_p_col = "p_value",
#'   gene_info = gene_position_hg19,
#'   gene_id_col = "gene_name",
#'   periph_candidates = colnames(toy_snp_example$p_trans),
#'   periph_mode = "SNP",
#'   snp_info = toy_snp_example$snp_info_hg19,
#'   n_cores = 1,
#'   show_progress = FALSE
#' )
#'
#' step2_snp <- calc_pair(
#'   mat_sig = step1_snp$mat.sig,
#'   mat_p = step1_snp$mat.p,
#'   p_burden = toy_snp_example$p_burden,
#'   periph_candidates = step1_snp$periph_candidate,
#'   periph_mode = "SNP",
#'   burden_gene_col = "gene_name",
#'   burden_p_col = "p_value",
#'   show_progress = FALSE
#' )
#'
#' step3_snp <- annotation_snp(
#'   calc_result = step2_snp,
#'   cis_gene_anno = toy_snp_example$cis_gene_anno,
#'   snp_info = toy_snp_example$snp_info_hg19,
#'   gene_info = gene_position_hg19,
#'   gene_id_col = "gene_name",
#'   show_progress = FALSE
#' )
#' }
#' @export
annotation_snp <- function(
    calc_result = NULL,
    cis_gene_anno = NULL,
    snp_info = NULL,
    gene_info = NULL,
    gene_id_col = NULL,
    loci_window = 5e5,
    show_progress = TRUE,
    verbose = TRUE,
    ...
) {
  dots <- list(...)

  .abort_removed_aliases(dots, c(
    "result.pair" = "'calc_result'",
    "result_pair" = "'calc_result'",
    "snp_map" = "'cis_gene_anno'",
    "uniq_snp" = "'cis_gene_anno'",
    "snp.map" = "'cis_gene_anno'",
    "snp_ref" = "'snp_info'",
    "SNP.ref" = "'snp_info'",
    "ref_table" = "'gene_info'",
    "ref.table" = "'gene_info'",
    "ref_id_col" = "'gene_id_col'",
    "ref.id.col" = "'gene_id_col'",
    "loci.window" = "'loci_window'"
  ), call = sys.call())

  .warn_unused_dots(dots, "annotation_snp")

  if (is.null(calc_result) || !is.list(calc_result) || is.null(calc_result$pairs_dact)) {
    stop("annotation_snp requires calc_result with `pairs_dact`.")
  }
  missing_args <- character()
  if (is.null(snp_info)) missing_args <- c(missing_args, "snp_info")
  if (is.null(gene_info)) missing_args <- c(missing_args, "gene_info")
  if (is.null(gene_id_col)) missing_args <- c(missing_args, "gene_id_col")
  if (length(missing_args) > 0L) {
    stop(
      paste0(
        "annotation_snp missing required arguments: ",
        paste(missing_args, collapse = ", "),
        ".\nExample:\n",
        "annotation(calc_result = step2, periph_mode = \"SNP\", ",
        "cis_gene_anno = snp2gene, snp_info = trans.eqtl, ",
        "gene_info = gene_position, gene_id_col = \"gene_name\")"
      )
    )
  }
  if (!is.numeric(loci_window) || length(loci_window) != 1L || !is.finite(loci_window) || loci_window <= 0) {
    stop("loci_window must be a single positive number.")
  }

  ref_table_norm <- .normalize_ref_table(gene_info, ref_id_col = gene_id_col)
  .validate_ref_id_col(ref_table_norm, gene_id_col)

  pairs <- as.data.frame(calc_result$pairs_dact, stringsAsFactors = FALSE)
  required_cols <- c("periph_cand", "med_gene", "DANDELION_pval", "burden_pval")
  miss <- setdiff(required_cols, colnames(pairs))
  if (length(miss) > 0L) {
    stop(sprintf("calc_result$pairs_dact is missing columns: %s", paste(miss, collapse = ", ")))
  }

  if (!("rsid" %in% colnames(pairs))) {
    pairs$rsid <- as.character(pairs$periph_cand)
  }

  if (is.null(cis_gene_anno)) {
    .emit_info(
      "cis_gene_anno is NULL; skipping cis-eQTL annotation and using nearest-TSS fallback for all SNPs.",
      verbose = verbose
    )
    map_df <- data.frame(
      SNP = character(),
      periph_anno = character(),
      cis_gene_all = character(),
      cis_gene_n = integer(),
      stringsAsFactors = FALSE
    )
  } else {
    if (!is.data.frame(cis_gene_anno)) {
      stop("cis_gene_anno must be a data.frame with columns SNP and GeneSymbol.")
    }
    cis_gene_anno <- as.data.frame(cis_gene_anno, stringsAsFactors = FALSE)

    req_map <- c("SNP", "GeneSymbol")
    miss_map <- setdiff(req_map, colnames(cis_gene_anno))
    if (length(miss_map) > 0L) {
      stop(
        sprintf(
          "cis_gene_anno is missing columns: %s. Current columns: %s",
          paste(miss_map, collapse = ", "),
          paste(colnames(cis_gene_anno), collapse = ", ")
        )
      )
    }

    map_df <- as.data.frame(cis_gene_anno[, req_map, drop = FALSE], stringsAsFactors = FALSE)
    map_df$SNP <- as.character(map_df$SNP)
    map_df$GeneSymbol <- as.character(map_df$GeneSymbol)
    map_df$SNP <- trimws(map_df$SNP)
    map_df$GeneSymbol <- trimws(map_df$GeneSymbol)
    keep_map <- !is.na(map_df$SNP) & nzchar(map_df$SNP) & !is.na(map_df$GeneSymbol) & nzchar(map_df$GeneSymbol)
    map_df <- map_df[keep_map, , drop = FALSE]

    if (nrow(map_df) > 0L) {
      split_sym <- split(map_df$GeneSymbol, map_df$SNP)
      map_snp <- names(split_sym)
      map_all <- vapply(
        split_sym,
        function(x) paste(sort(unique(x)), collapse = "|"),
        character(1L)
      )
      map_n <- vapply(
        split_sym,
        function(x) as.integer(length(unique(x))),
        integer(1L)
      )
      map_pick <- vapply(
        split_sym,
        function(x) sort(unique(x))[1],
        character(1L)
      )

      map_df <- data.frame(
        SNP = map_snp,
        periph_anno = map_pick,
        cis_gene_all = map_all,
        cis_gene_n = map_n,
        stringsAsFactors = FALSE
      )
    } else {
      map_df <- data.frame(
        SNP = character(),
        periph_anno = character(),
        cis_gene_all = character(),
        cis_gene_n = integer(),
        stringsAsFactors = FALSE
      )
    }
  }

  map_hit <- map_df[match(as.character(pairs$rsid), map_df$SNP), , drop = FALSE]
  pairs$periph_anno <- map_hit$periph_anno
  pairs$cis_gene_all <- map_hit$cis_gene_all
  pairs$cis_gene_n <- as.integer(ifelse(is.na(map_hit$cis_gene_n), 0L, map_hit$cis_gene_n))
  pairs$anno_type <- ifelse(!is.na(pairs$periph_anno) & nzchar(pairs$periph_anno), "cis_eqtl", NA_character_)
  pairs$nearest_dist_bp <- rep(NA_real_, nrow(pairs))

  non_cis <- unique(as.character(pairs$rsid)[is.na(pairs$periph_anno) | !nzchar(pairs$periph_anno)])
  non_cis <- non_cis[nzchar(non_cis)]

  if (length(non_cis) > 0L) {
    nearest_df <- .annotate_nearest_tss(
      rsids = non_cis,
      snp_info = snp_info,
      ref_table = ref_table_norm,
      ref_id_col = gene_id_col,
      show_progress = show_progress
    )

    loc <- which(is.na(pairs$periph_anno) | !nzchar(pairs$periph_anno))
    fill_anno <- nearest_df$nearest_anno[match(as.character(pairs$rsid[loc]), nearest_df$rsid)]
    fill_dist <- nearest_df$nearest_dist_bp[match(as.character(pairs$rsid[loc]), nearest_df$rsid)]

    pairs$periph_anno[loc] <- fill_anno
    pairs$nearest_dist_bp[loc] <- fill_dist
    pairs$anno_type[loc] <- ifelse(!is.na(fill_anno) & nzchar(fill_anno), "nearest_tss", "unresolved")

    if (isTRUE(verbose)) {
      unresolved <- unique(as.character(pairs$rsid)[pairs$anno_type == "unresolved"])
      if (length(unresolved) > 0L) {
        .emit_info(sprintf("%d SNPs remain unresolved after nearest_tss annotation.", length(unresolved)), verbose = verbose)
      }
    }
  }

  pair_key <- paste(pairs$rsid, pairs$med_gene, sep = "__")
  gene_pair <- pairs[!duplicated(pair_key), , drop = FALSE]
  gene_pair <- gene_pair[!is.na(gene_pair$periph_anno) & nzchar(gene_pair$periph_anno), , drop = FALSE]

  if (nrow(gene_pair) > 0L) {
    .emit_info(
      sprintf("Collapsing peripheral loci with window = %s bp (SNP mode)", format(loci_window, scientific = FALSE)),
      verbose = verbose
    )
    gene_pair <- .collapse_gene_regions(
      gene_pair = gene_pair,
      ref_table = ref_table_norm,
      ref_id_col = gene_id_col,
      anno_col = "periph_anno",
      show_progress = show_progress,
      window = loci_window
    )
    if (isTRUE(verbose) && "region" %in% colnames(gene_pair)) {
      .emit_info(sprintf("Collapsed loci count: %d", length(unique(gene_pair$region))), verbose = verbose)
    }
  }

  out <- calc_result
  out$pairs_annotated <- pairs
  out$gene_pair_annotated <- gene_pair
  out$unresolved_rsid <- unique(as.character(pairs$rsid)[pairs$anno_type == "unresolved"])
  out
}

#' Annotate GENE-mode pair results
#'
#' `annotation_gene()` adds gene-centered annotations to the pair-level results
#' produced by `calc_pair_gene()` or `calc_pair()` in GENE mode.
#'
#' @details
#' `annotation_gene()` annotates the peripheral gene and mediation gene for each
#' retained pair using the gene information supplied in `gene_info`. When gene
#' identifiers are represented by Ensembl gene IDs, the function can use
#' `symbol_col` to map them to more interpretable gene symbols. If no valid
#' symbol mapping is available, the original identifiers are retained.
#'
#' The function returns annotated pair tables that can be passed directly to
#' `find_gene_chain()` for downstream chain-level analysis.
#'
#' @inheritParams annotation_snp
#' @inheritSection annotation_snp Pair statistics and regions
#' @param symbol_col The column name in `gene_info` that contains gene symbols.
#'   When `periph_candidates` and `med_gene` are represented by Ensembl gene
#'   IDs, this column is used to convert them to more interpretable gene symbols
#'   in the annotation output. If no valid symbol mapping is available, the
#'   original identifiers are retained.
#'
#' @return The input `calc_result` augmented with the following components:
#' - `pairs_annotated`: the GENE-mode pair table with peripheral and mediation
#'   gene annotations added.
#' - `gene_pair_annotated`: a non-redundant annotated pair table used for
#'   downstream summarization and chain analysis.
#'
#' The annotated pair tables may include the following additional columns:
#' - `periph_anno`: the annotated label for the peripheral gene.
#' - `med_gene_anno`: the annotated label for the mediation gene.
#' - `anno_type`: the annotation type, typically `ensg_to_symbol` when symbol
#'   mapping is applied, or `original_id` when the original identifiers are
#'   retained.
#'
#' @examples
#' \dontrun{
#' data(toy_gene_example, package = "DANDELIONdev2")
#' data(gene_position_hg19, package = "DANDELIONdev2")
#'
#' step1_gene <- med_gene(
#'   p_trans = toy_gene_example$p_trans,
#'   p_burden = toy_gene_example$p_burden,
#'   burden_gene_col = "gene_name",
#'   burden_p_col = "p_value",
#'   gene_info = gene_position_hg19,
#'   gene_id_col = "gene_name",
#'   periph_candidates = colnames(toy_gene_example$p_trans),
#'   periph_mode = "GENE",
#'   n_cores = 1,
#'   show_progress = FALSE
#' )
#'
#' step2_gene <- calc_pair(
#'   mat_sig = step1_gene$mat.sig,
#'   mat_p = step1_gene$mat.p,
#'   p_burden = toy_gene_example$p_burden,
#'   periph_candidates = step1_gene$periph_candidate,
#'   periph_mode = "GENE",
#'   burden_gene_col = "gene_name",
#'   burden_p_col = "p_value",
#'   show_progress = FALSE
#' )
#'
#' step3_gene <- annotation_gene(
#'   calc_result = step2_gene,
#'   gene_info = gene_position_hg19,
#'   gene_id_col = "gene_name",
#'   symbol_col = "gene_name",
#'   show_progress = FALSE
#' )
#' }
#' @export
annotation_gene <- function(
    calc_result = NULL,
    gene_info = NULL,
    gene_id_col = NULL,
    symbol_col = NULL,
    loci_window = 5e5,
    show_progress = TRUE,
    verbose = TRUE,
    ...
) {
  dots <- list(...)

  .abort_removed_aliases(dots, c(
    "result.pair" = "'calc_result'",
    "result_pair" = "'calc_result'",
    "ref_table" = "'gene_info'",
    "ref.table" = "'gene_info'",
    "ref_id_col" = "'gene_id_col'",
    "ref.id.col" = "'gene_id_col'",
    "gene_symbol_col" = "'symbol_col'",
    "loci.window" = "'loci_window'"
  ), call = sys.call())

  .warn_unused_dots(dots, "annotation_gene")

  if (is.null(calc_result) || !is.list(calc_result) || is.null(calc_result$pairs_dact)) {
    stop("annotation_gene requires calc_result with `pairs_dact`.")
  }
  missing_args <- character()
  if (is.null(gene_info)) missing_args <- c(missing_args, "gene_info")
  if (is.null(gene_id_col)) missing_args <- c(missing_args, "gene_id_col")
  if (length(missing_args) > 0L) {
    stop(
      paste0(
        "annotation_gene missing required arguments: ",
        paste(missing_args, collapse = ", "),
        ".\nExample:\n",
        "annotation(calc_result = step2, periph_mode = \"GENE\", ",
        "gene_info = gene_position, gene_id_col = \"gene_name\")"
      )
    )
  }
  if (!is.numeric(loci_window) || length(loci_window) != 1L || !is.finite(loci_window) || loci_window <= 0) {
    stop("loci_window must be a single positive number.")
  }

  ref_table_norm <- .normalize_ref_table(gene_info, ref_id_col = gene_id_col)
  .validate_ref_id_col(ref_table_norm, gene_id_col)

  pairs <- as.data.frame(calc_result$pairs_dact, stringsAsFactors = FALSE)
  required_cols <- c("periph_cand", "med_gene", "DANDELION_pval", "burden_pval")
  miss <- setdiff(required_cols, colnames(pairs))
  if (length(miss) > 0L) {
    stop(sprintf("calc_result$pairs_dact is missing columns: %s", paste(miss, collapse = ", ")))
  }

  id2sym <- .build_id_to_symbol_map(ref_table_norm, id_col = gene_id_col, symbol_col = symbol_col)

  pairs$periph_anno <- as.character(pairs$periph_cand)
  pairs$med_gene_anno <- as.character(pairs$med_gene)
  pairs$anno_type <- rep("original_id", nrow(pairs))

  ensg_pat <- "^ENSG[0-9]+(\\.[0-9]+)?$"

  if (!is.null(id2sym)) {
    periph_is_ensg <- grepl(ensg_pat, pairs$periph_cand)
    med_is_ensg <- grepl(ensg_pat, pairs$med_gene)

    idx_periph <- which(periph_is_ensg)
    if (length(idx_periph) > 0L) {
      periph_map <- id2sym[as.character(pairs$periph_cand[idx_periph])]
      keep_periph <- !is.na(periph_map) & nzchar(as.character(periph_map))
      if (any(keep_periph)) {
        pairs$periph_anno[idx_periph[keep_periph]] <- as.character(periph_map[keep_periph])
      }
    } else {
      keep_periph <- logical(0)
    }

    idx_med <- which(med_is_ensg)
    if (length(idx_med) > 0L) {
      med_map <- id2sym[as.character(pairs$med_gene[idx_med])]
      keep_med <- !is.na(med_map) & nzchar(as.character(med_map))
      if (any(keep_med)) {
        pairs$med_gene_anno[idx_med[keep_med]] <- as.character(med_map[keep_med])
      }
    } else {
      keep_med <- logical(0)
    }

    converted <- rep(FALSE, nrow(pairs))
    if (length(idx_periph) > 0L && length(keep_periph) > 0L) {
      converted[idx_periph[keep_periph]] <- TRUE
    }
    if (length(idx_med) > 0L && length(keep_med) > 0L) {
      converted[idx_med[keep_med]] <- TRUE
    }
    pairs$anno_type[converted] <- "ensg_to_symbol"
  } else if (isTRUE(verbose)) {
    .emit_info("No usable ID-to-symbol mapping found; annotation kept as original ids.", verbose = verbose)
  }

  pair_key <- paste(pairs$periph_cand, pairs$med_gene, sep = "__")
  gene_pair <- pairs[!duplicated(pair_key), , drop = FALSE]
  gene_pair <- gene_pair[!is.na(gene_pair$periph_anno) & nzchar(gene_pair$periph_anno), , drop = FALSE]

  collapse_id_col <- if (!is.null(symbol_col) && symbol_col %in% colnames(ref_table_norm)) symbol_col else gene_id_col
  if (nrow(gene_pair) > 0L) {
    .emit_info(
      sprintf("Collapsing peripheral loci with window = %s bp (GENE mode)", format(loci_window, scientific = FALSE)),
      verbose = verbose
    )
    gene_pair <- .collapse_gene_regions(
      gene_pair = gene_pair,
      ref_table = ref_table_norm,
      ref_id_col = collapse_id_col,
      anno_col = "periph_anno",
      show_progress = show_progress,
      window = loci_window
    )
    if (isTRUE(verbose) && "region" %in% colnames(gene_pair)) {
      .emit_info(sprintf("Collapsed loci count: %d", length(unique(gene_pair$region))), verbose = verbose)
    }
  }

  out <- calc_result
  out$pairs_annotated <- pairs
  out$gene_pair_annotated <- gene_pair
  out
}

#' Annotate summarized distal-to-proximal pairs
#'
#' `annotation()` is the third step of the DANDELION workflow. It annotates
#' pair-level results from `calc_pair()` using either SNP-mode or GENE-mode
#' annotation logic, depending on `periph_mode`.
#'
#' @details
#' `annotation()` is a mode-dispatch wrapper around `annotation_snp()` and
#' `annotation_gene()`. It accepts the pair-summary output from `calc_pair()`,
#' or the `calc_result` component returned by `dandelion()`, and applies the
#' appropriate annotation workflow according to `periph_mode`.
#'
#' In SNP mode, the function adds cis-gene annotations when available and falls
#' back to nearest-TSS annotation when cis-gene annotation is missing or
#' unresolved. In GENE mode, the function annotates peripheral and mediation
#' genes using the provided gene identifier and optional symbol mapping. The
#' annotated result can be passed directly to `find_gene_chain()` for downstream
#' chain analysis.
#'
#' @inheritParams annotation_snp
#' @inheritSection annotation_snp Pair statistics and regions
#' @param periph_mode Either `"SNP"` or `"GENE"`. If `NULL`, the function uses
#'   `calc_result$meta$periph_mode`.
#'
#' @return The annotated `calc_result` object. The output typically includes
#'   `pairs_annotated`, `gene_pair_annotated`, and additional mode-specific
#'   components such as unresolved SNPs in SNP mode.
#'
#' @examples
#' \dontrun{
#' data(toy_snp_example, package = "DANDELIONdev2")
#' data(gene_position_hg19, package = "DANDELIONdev2")
#'
#' step1_snp <- med_gene(
#'   p_trans = toy_snp_example$p_trans,
#'   p_burden = toy_snp_example$p_burden,
#'   burden_gene_col = "gene_name",
#'   burden_p_col = "p_value",
#'   gene_info = gene_position_hg19,
#'   gene_id_col = "gene_name",
#'   periph_candidates = colnames(toy_snp_example$p_trans),
#'   periph_mode = "SNP",
#'   snp_info = toy_snp_example$snp_info_hg19,
#'   n_cores = 1,
#'   show_progress = FALSE
#' )
#'
#' step2_snp <- calc_pair(
#'   mat_sig = step1_snp$mat.sig,
#'   mat_p = step1_snp$mat.p,
#'   p_burden = toy_snp_example$p_burden,
#'   periph_candidates = step1_snp$periph_candidate,
#'   periph_mode = "SNP",
#'   burden_gene_col = "gene_name",
#'   burden_p_col = "p_value",
#'   show_progress = FALSE
#' )
#'
#' step3_snp <- annotation(
#'   calc_result = step2_snp,
#'   periph_mode = "SNP",
#'   cis_gene_anno = toy_snp_example$cis_gene_anno,
#'   snp_info = toy_snp_example$snp_info_hg19,
#'   gene_info = gene_position_hg19,
#'   gene_id_col = "gene_name",
#'   show_progress = FALSE
#' )
#' }
#' @export
annotation <- function(
    calc_result = NULL,
    periph_mode = NULL,
    loci_window = 5e5,
    show_progress = TRUE,
    verbose = TRUE,
    ...
) {
  if (!is.null(calc_result) && is.list(calc_result) && is.null(calc_result$pairs_dact)) {
    if (!is.null(calc_result$calc_result) && is.list(calc_result$calc_result)) {
      calc_result <- calc_result$calc_result
    } else if (!is.null(calc_result$calc_pair) && is.list(calc_result$calc_pair)) {
      calc_result <- calc_result$calc_pair
    }
  }

  dots <- list(...)
  .abort_removed_aliases(dots, c(
    "periph.type" = "'periph_mode'",
    "gene1.type" = "'periph_mode'",
    "loci.window" = "'loci_window'"
  ), call = sys.call())

  mode_from_input <- NULL
  if (!is.null(periph_mode) && length(periph_mode) > 0L && nzchar(trimws(as.character(periph_mode[1])))) {
    mode_from_input <- .normalize_periph_mode(periph_mode, arg_name = "periph_mode")
  }

  mode_from_meta <- NULL
  if (!is.null(calc_result) && is.list(calc_result) && !is.null(calc_result$meta) &&
      is.list(calc_result$meta) && !is.null(calc_result$meta$periph_mode)) {
    mode_from_meta <- .normalize_periph_mode(calc_result$meta$periph_mode, arg_name = "calc_result$meta$periph_mode")
  }

  if (is.null(mode_from_input)) {
    if (is.null(mode_from_meta)) {
      stop(
        paste0(
          "annotation requires `periph_mode`, or calc_result$meta$periph_mode.\n",
          "Example:\nannotation(calc_result = step2, periph_mode = \"SNP\", ",
          "cis_gene_anno = snp2gene, snp_info = trans.eqtl, gene_info = gene_position, gene_id_col = \"gene_name\")"
        )
      )
    }
    periph_mode <- mode_from_meta
  } else {
    periph_mode <- mode_from_input
    if (!is.null(mode_from_meta) && !identical(periph_mode, mode_from_meta)) {
      stop(
        sprintf(
          "periph_mode mismatch: input is '%s' but calc_result$meta$periph_mode is '%s'.",
          periph_mode, mode_from_meta
        )
      )
    }
  }

  if (periph_mode == "SNP") {
    do.call(annotation_snp, c(list(
      calc_result = calc_result,
      loci_window = loci_window,
      show_progress = show_progress,
      verbose = verbose
    ), dots))
  } else {
    do.call(annotation_gene, c(list(
      calc_result = calc_result,
      loci_window = loci_window,
      show_progress = show_progress,
      verbose = verbose
    ), dots))
  }
}

#' Extract gene chains from annotated pair results
#'
#' `find_gene_chain()` builds a directed graph from annotated
#' distal-to-proximal pairs and extracts simple multi-step gene chains for
#' downstream interpretation.
#'
#' @details
#' `find_gene_chain()` takes the annotated output from `annotation()`,
#' `annotation_snp()`, or `annotation_gene()` and interprets each pair as a
#' directed edge from a peripheral annotation to a mediation-gene annotation.
#' The function then searches for simple paths in this directed graph and
#' retains chains that contain at least `min_med_nodes` mediator nodes.
#'
#' By default, the function uses `pairs_annotated`, but
#' `gene_pair_annotated` can also be used through the `table` argument. The
#' search depth is controlled by `max_depth`, and duplicated chains can be
#' removed with `deduplicate = TRUE`.
#'
#' The function preferentially uses `periph_anno` and `med_gene_anno` to define
#' graph edges; if these columns are unavailable, it falls back to
#' `periph_cand` and `med_gene`.
#'
#' @param annotation_result Result list returned by `annotation()`,
#'   `annotation_snp()`, or `annotation_gene()`.
#' @param table The annotated pair table used to build the graph. Supported
#'   options are `"pairs_annotated"` and `"gene_pair_annotated"`. The default
#'   is `"pairs_annotated"`.
#' @param min_med_nodes The minimum number of mediator nodes required to retain
#'   a chain.
#' @param max_depth The maximum path length explored during graph traversal.
#' @param deduplicate Logical; whether to remove duplicated chains after
#'   traversal.
#' @param verbose Logical; whether to print informative runtime messages. If no
#'   chains satisfy the current settings, a warning is emitted when
#'   `verbose = TRUE`.
#'
#' @return A list with the following components:
#' - `chain_summary`: a data frame summarizing each retained chain, including
#'   the chain identifier, mode, number of nodes, number of mediator nodes, and
#'   the full chain string.
#' - `chain_edges`: a data frame listing the stepwise edges for each retained
#'   chain.
#' - `edge_table`: a data frame of unique directed edges used to build the
#'   graph.
#'
#' In GENE mode, `rsid_support` is omitted from the returned tables when SNP
#' support is not relevant. If no valid annotated edges are available, or no
#' chains satisfy the requested settings, the function returns empty but
#' structurally valid outputs.
#'
#' @examples
#' \dontrun{
#' data(toy_gene_example, package = "DANDELIONdev2")
#' data(gene_position_hg19, package = "DANDELIONdev2")
#'
#' step1_gene <- med_gene(
#'   p_trans = toy_gene_example$p_trans,
#'   p_burden = toy_gene_example$p_burden,
#'   burden_gene_col = "gene_name",
#'   burden_p_col = "p_value",
#'   gene_info = gene_position_hg19,
#'   gene_id_col = "gene_name",
#'   periph_candidates = colnames(toy_gene_example$p_trans),
#'   periph_mode = "GENE",
#'   n_cores = 1,
#'   show_progress = FALSE
#' )
#'
#' step2_gene <- calc_pair(
#'   mat_sig = step1_gene$mat.sig,
#'   mat_p = step1_gene$mat.p,
#'   p_burden = toy_gene_example$p_burden,
#'   periph_candidates = step1_gene$periph_candidate,
#'   periph_mode = "GENE",
#'   burden_gene_col = "gene_name",
#'   burden_p_col = "p_value",
#'   show_progress = FALSE
#' )
#'
#' step3_gene <- annotation_gene(
#'   calc_result = step2_gene,
#'   gene_info = gene_position_hg19,
#'   gene_id_col = "gene_name",
#'   symbol_col = "gene_name",
#'   show_progress = FALSE
#' )
#'
#' chains_gene <- find_gene_chain(
#'   annotation_result = step3_gene,
#'   table = "pairs_annotated",
#'   min_med_nodes = 2,
#'   max_depth = 6,
#'   deduplicate = TRUE,
#'   verbose = FALSE
#' )
#' }
#' @export
find_gene_chain <- function(
    annotation_result = NULL,
    table = c("pairs_annotated", "gene_pair_annotated"),
    min_med_nodes = 2L,
    max_depth = 6L,
    deduplicate = TRUE,
    verbose = TRUE
) {
  table <- match.arg(table)

  if (is.null(annotation_result) || !is.list(annotation_result)) {
    stop("annotation_result must be a list returned by annotation_snp(), annotation_gene(), or annotation().")
  }
  if (is.null(annotation_result[[table]])) {
    stop(sprintf("annotation_result does not contain '%s'.", table))
  }

  mode_hint <- NA_character_
  if (!is.null(annotation_result$meta) && is.list(annotation_result$meta) &&
      !is.null(annotation_result$meta$periph_mode)) {
    mode_raw <- toupper(trimws(as.character(annotation_result$meta$periph_mode[1])))
    if (mode_raw %in% c("SNP", "GENE")) mode_hint <- mode_raw
  }

  min_med_nodes <- as.integer(min_med_nodes[1])
  max_depth <- as.integer(max_depth[1])
  if (!is.finite(min_med_nodes) || min_med_nodes < 1L) {
    stop("min_med_nodes must be an integer >= 1.")
  }
  if (!is.finite(max_depth) || max_depth < 2L) {
    stop("max_depth must be an integer >= 2.")
  }

  empty_summary <- data.frame(
    chain_id = character(),
    mode = character(),
    n_nodes = integer(),
    n_med_nodes = integer(),
    chain = character(),
    stringsAsFactors = FALSE
  )
  empty_edges <- data.frame(
    chain_id = character(),
    step = integer(),
    from_gene = character(),
    to_gene = character(),
    edge_n = integer(),
    rsid_support = character(),
    anno_type = character(),
    stringsAsFactors = FALSE
  )
  empty_edge_table <- data.frame(
    from_gene = character(),
    to_gene = character(),
    edge_n = integer(),
    rsid_support = character(),
    anno_type = character(),
    stringsAsFactors = FALSE
  )

  df <- as.data.frame(annotation_result[[table]], stringsAsFactors = FALSE)
  has_rsid_input <- "rsid" %in% colnames(df)
  keep_rsid_support <- if (!is.na(mode_hint) && nzchar(mode_hint)) mode_hint == "SNP" else has_rsid_input

  .finalize_out <- function(out) {
    if (!isTRUE(keep_rsid_support)) {
      if (is.data.frame(out$chain_edges) && "rsid_support" %in% colnames(out$chain_edges)) {
        out$chain_edges$rsid_support <- NULL
      }
      if (is.data.frame(out$edge_table) && "rsid_support" %in% colnames(out$edge_table)) {
        out$edge_table$rsid_support <- NULL
      }
    }
    out
  }

  if (nrow(df) == 0L) {
    return(.finalize_out(list(
      chain_summary = empty_summary,
      chain_edges = empty_edges,
      edge_table = empty_edge_table
    )))
  }

  from_col <- if ("periph_anno" %in% colnames(df)) {
    "periph_anno"
  } else if ("periph_cand" %in% colnames(df)) {
    "periph_cand"
  } else {
    stop(sprintf("'%s' must contain 'periph_anno' (or fallback 'periph_cand').", table))
  }

  to_col <- if ("med_gene_anno" %in% colnames(df)) {
    "med_gene_anno"
  } else if ("med_gene" %in% colnames(df)) {
    "med_gene"
  } else {
    stop(sprintf("'%s' must contain 'med_gene' (or 'med_gene_anno').", table))
  }

  edges <- data.frame(
    from_gene = trimws(as.character(df[[from_col]])),
    to_gene = trimws(as.character(df[[to_col]])),
    rsid = if ("rsid" %in% colnames(df)) as.character(df$rsid) else rep(NA_character_, nrow(df)),
    anno_type = if ("anno_type" %in% colnames(df)) as.character(df$anno_type) else rep(NA_character_, nrow(df)),
    stringsAsFactors = FALSE
  )
  keep <- !is.na(edges$from_gene) & nzchar(edges$from_gene) &
    !is.na(edges$to_gene) & nzchar(edges$to_gene) &
    edges$from_gene != edges$to_gene
  edges <- edges[keep, , drop = FALSE]

  if (nrow(edges) == 0L) {
    return(.finalize_out(list(
      chain_summary = empty_summary,
      chain_edges = empty_edges,
      edge_table = empty_edge_table
    )))
  }

  edge_key <- paste(edges$from_gene, edges$to_gene, sep = "\r")
  split_idx <- split(seq_len(nrow(edges)), edge_key)
  edge_list <- lapply(split_idx, function(idx) {
    rs <- unique(trimws(edges$rsid[idx]))
    rs <- rs[!is.na(rs) & nzchar(rs)]
    at <- unique(trimws(edges$anno_type[idx]))
    at <- at[!is.na(at) & nzchar(at)]

    data.frame(
      from_gene = edges$from_gene[idx[1]],
      to_gene = edges$to_gene[idx[1]],
      edge_n = as.integer(length(idx)),
      rsid_support = if (length(rs) > 0L) paste(rs, collapse = "|") else NA_character_,
      anno_type = if (length(at) > 0L) paste(at, collapse = "|") else NA_character_,
      stringsAsFactors = FALSE
    )
  })

  edge_table <- do.call(rbind, edge_list)
  edge_table <- edge_table[order(edge_table$from_gene, edge_table$to_gene), , drop = FALSE]
  rownames(edge_table) <- NULL

  med_nodes <- unique(as.character(edge_table$to_gene))
  adj <- split(edge_table$to_gene, edge_table$from_gene)
  start_nodes <- sort(unique(edge_table$from_gene))

  paths <- list()
  path_i <- 0L
  add_path <- function(x) {
    path_i <<- path_i + 1L
    paths[[path_i]] <<- x
    invisible(NULL)
  }

  dfs <- function(path_vec) {
    n_node <- length(path_vec)
    n_med <- sum(path_vec %in% med_nodes)

    if (n_node >= 2L && n_med >= min_med_nodes) {
      add_path(path_vec)
    }
    if (n_node >= max_depth) {
      return(invisible(NULL))
    }

    current <- path_vec[n_node]
    next_nodes <- adj[[current]]
    if (is.null(next_nodes) || length(next_nodes) == 0L) {
      return(invisible(NULL))
    }

    for (nx in next_nodes) {
      if (nx %in% path_vec) next
      dfs(c(path_vec, nx))
    }

    invisible(NULL)
  }

  for (s in start_nodes) {
    dfs(s)
  }

  if (length(paths) == 0L) {
    if (isTRUE(verbose)) {
      warning("No chain found under current min_med_nodes/max_depth settings.", call. = FALSE)
    }
    mode <- mode_hint
    return(.finalize_out(list(
      chain_summary = empty_summary,
      chain_edges = empty_edges,
      edge_table = edge_table,
      mode = mode
    )))
  }

  chain <- vapply(paths, function(x) paste(x, collapse = " -> "), character(1L))
  n_nodes <- as.integer(vapply(paths, length, integer(1L)))
  n_med_nodes <- as.integer(vapply(paths, function(x) sum(x %in% med_nodes), integer(1L)))

  if (isTRUE(deduplicate)) {
    keep_chain <- !duplicated(chain)
    paths <- paths[keep_chain]
    chain <- chain[keep_chain]
    n_nodes <- n_nodes[keep_chain]
    n_med_nodes <- n_med_nodes[keep_chain]
  }

  mode <- mode_hint

  chain_id <- paste0("C", seq_along(chain))
  chain_summary <- data.frame(
    chain_id = chain_id,
    mode = rep(mode, length(chain)),
    n_nodes = n_nodes,
    n_med_nodes = n_med_nodes,
    chain = chain,
    stringsAsFactors = FALSE
  )

  edge_key_tbl <- paste(edge_table$from_gene, edge_table$to_gene, sep = "\r")
  edge_n_map <- stats::setNames(edge_table$edge_n, edge_key_tbl)
  rsid_map <- stats::setNames(edge_table$rsid_support, edge_key_tbl)
  anno_map <- stats::setNames(edge_table$anno_type, edge_key_tbl)

  chain_edge_rows <- list()
  row_i <- 0L
  for (i in seq_along(paths)) {
    nodes <- paths[[i]]
    if (length(nodes) < 2L) next
    for (j in seq_len(length(nodes) - 1L)) {
      from <- nodes[j]
      to <- nodes[j + 1L]
      key <- paste(from, to, sep = "\r")
      row_i <- row_i + 1L
      chain_edge_rows[[row_i]] <- data.frame(
        chain_id = chain_id[i],
        step = as.integer(j),
        from_gene = from,
        to_gene = to,
        edge_n = as.integer(edge_n_map[[key]]),
        rsid_support = as.character(rsid_map[[key]]),
        anno_type = as.character(anno_map[[key]]),
        stringsAsFactors = FALSE
      )
    }
  }

  chain_edges <- if (length(chain_edge_rows) > 0L) {
    do.call(rbind, chain_edge_rows)
  } else {
    empty_edges
  }

  .finalize_out(list(
    chain_summary = chain_summary,
    chain_edges = chain_edges,
    edge_table = edge_table
  ))
}

#' Run the end-to-end DANDELION core workflow
#'
#' `dandelion()` is a convenience wrapper that combines `med_gene()` and
#' `calc_pair()` into a single call and returns both intermediate and pair-level
#' results.
#'
#' @details
#' `dandelion()` runs the first two stages of the DANDELION workflow. It first
#' calls `med_gene()` to identify significant mediation targets for each
#' peripheral candidate, and then passes the retained peripheral candidates to
#' `calc_pair()` to generate pair-level summaries.
#'
#' This wrapper does not perform annotation. To continue the workflow, the
#' returned `calc_result` should be passed to `annotation()`,
#' `annotation_snp()`, or `annotation_gene()`, and the annotated result can then
#' be used by `find_gene_chain()`.
#'
#' If `med_gene()` detects no retained peripheral candidates, `dandelion()` does
#' not error. Instead, it returns the normal `med_result` together with a
#' structurally valid but empty `calc_result`, allowing downstream functions to
#' handle the empty-result case consistently.
#'
#' @inheritParams med_gene
#' @inherit med_gene references
#' @inheritSection med_gene MDACT calibration
#' @seealso [med_gene()], [update_fdr()]
#' @param burden_threshold The burden p-value threshold forwarded to
#'   `calc_pair()` to classify mediation genes into burden-significant and
#'   burden-non-significant groups.
#'
#' @return A list with the following components:
#' - `med_result`: the result returned by `med_gene()`, including
#'   `periph_candidate`, `mat.sig`, and `mat.p`.
#' - `calc_result`: the result returned by `calc_pair()`, including pair-level
#'   summary tables and metadata.
#' - `med_gene`: an alias of `med_result`, retained for convenience.
#' - `calc_pair`: an alias of `calc_result`, retained for convenience.
#'
#' For MDACT, `med_result` also contains `mat.p_calibrated`, `mat.q`, `method`,
#' and `diagnostics`. Pair tables retain the uncalibrated joint score in
#' `DANDELION_pval` and add `DANDELION_qvalue`. Selection uses per-exposure
#' q-values at `target_fdr`, followed by the existing pair-summary rules.
#' `fdr_context` saves the burden input and method needed by [update_fdr()].
#' Save the complete return object with [saveRDS()] for later FDR updates.
#'
#' In empty-result cases, `calc_result` is returned as a structurally valid but
#' empty result object, with metadata recording the reason for the empty output.
#'
#' @examples
#' \dontrun{
#' data(toy_snp_example, package = "DANDELIONdev2")
#' data(gene_position_hg19, package = "DANDELIONdev2")
#'
#' fit_snp <- dandelion(
#'   p_trans = toy_snp_example$p_trans,
#'   p_burden = toy_snp_example$p_burden,
#'   burden_gene_col = "gene_name",
#'   burden_p_col = "p_value",
#'   gene_info = gene_position_hg19,
#'   gene_id_col = "gene_name",
#'   periph_candidates = colnames(toy_snp_example$p_trans),
#'   periph_mode = "SNP",
#'   snp_info = toy_snp_example$snp_info_hg19,
#'   n_cores = 1,
#'   show_progress = FALSE
#' )
#'
#' anno_snp <- annotation(
#'   calc_result = fit_snp$calc_result,
#'   periph_mode = "SNP",
#'   cis_gene_anno = toy_snp_example$cis_gene_anno,
#'   snp_info = toy_snp_example$snp_info_hg19,
#'   gene_info = gene_position_hg19,
#'   gene_id_col = "gene_name",
#'   show_progress = FALSE
#' )
#' }
#' @export
dandelion <- function(
    p_trans = NULL,
    p_burden = NULL,
    gene_info = NULL,
    gene_id_col = NULL,
    periph_candidates = NULL,
    periph_mode = NULL,
    target_fdr = 0.1,
    dist = 5e6,
    snp_info = NULL,
    burden_threshold = 1e-5,
    n_cores = 1,
    show_progress = TRUE,
    burden_gene_col = "gene_name",
    burden_p_col = "pval",
    parallel_backend = c("auto", "mclapply", "psock"),
    chunk_size = NULL,
    verbose = TRUE,
    method = c("DACT", "MDACT"),
    ...
) {
  method <- match.arg(method)
  dots <- list(...)
  .abort_removed_aliases(dots, c(
    "p.trans" = "'p_trans'",
    "p.burden" = "'p_burden'",
    "p.wes" = "'p_burden'",
    "p_wes" = "'p_burden'",
    "ref_table" = "'gene_info'",
    "ref.table" = "'gene_info'",
    "ref_id_col" = "'gene_id_col'",
    "ref.id.col" = "'gene_id_col'",
    "periph.list" = "'periph_candidates'",
    "periph_cand" = "'periph_candidates'",
    "gene1.list" = "'periph_candidates'",
    "gene1" = "'periph_candidates'",
    "candidate" = "'periph_candidates'",
    "periph.type" = "'periph_mode'",
    "gene1.type" = "'periph_mode'",
    "target.fdr" = "'target_fdr'",
    "snp_ref" = "'snp_info'",
    "SNP.ref" = "'snp_info'",
    "n.cores" = "'n_cores'",
    "show.progress" = "'show_progress'",
    "p.burden.gene.col" = "'burden_gene_col'",
    "p.burden.p.col" = "'burden_p_col'",
    "parallel.backend" = "'parallel_backend'",
    "chunk.size" = "'chunk_size'"
  ), call = sys.call())

  periph_mode <- .normalize_periph_mode(periph_mode, arg_name = "periph_mode")

  med_res <- med_gene(
    p_trans = p_trans,
    method = method,
    p_burden = p_burden,
    gene_info = gene_info,
    gene_id_col = gene_id_col,
    periph_candidates = periph_candidates,
    periph_mode = periph_mode,
    target_fdr = target_fdr,
    dist = dist,
    snp_info = snp_info,
    n_cores = n_cores,
    show_progress = show_progress,
    burden_gene_col = burden_gene_col,
    burden_p_col = burden_p_col,
    parallel_backend = parallel_backend,
    chunk_size = chunk_size,
    verbose = verbose
  )

  if (length(med_res$periph_candidate) == 0L) {
    .emit_info(
      "Skipping calc_pair because med_gene detected no peripheral candidates.",
      verbose = verbose
    )
    calc_res <- .make_empty_calc_result(
      periph_mode = periph_mode,
      burden_threshold = burden_threshold,
      burden_gene_col = burden_gene_col,
      burden_p_col = burden_p_col,
      n_periph_input = 0L,
      n_periph_kept = 0L,
      empty_reason = "no_peripheral_candidates_detected"
    )
  } else {
    calc_res <- do.call(calc_pair, c(list(
      mat_sig = med_res$mat.sig,
      mat_p = med_res$mat.p,
      mat_q = med_res$mat.q,
      p_burden = p_burden,
      periph_candidates = med_res$periph_candidate,
      periph_mode = periph_mode,
      burden_threshold = burden_threshold,
      burden_gene_col = burden_gene_col,
      burden_p_col = burden_p_col,
      show_progress = show_progress,
      verbose = verbose
    ), dots))
  }

  if (method == "MDACT") calc_res <- .attach_pair_qvalues(calc_res, med_res$mat.q)
  out <- list(
    med_result = med_res,
    calc_result = calc_res,
    med_gene = med_res,
    calc_pair = calc_res
  )
  if (method == "MDACT") {
    burden <- .normalize_p_burden(p_burden, burden_gene_col, burden_p_col)
    out$fdr_context <- list(p_burden = burden[rownames(med_res$mat.p)],
      target_fdr = target_fdr, method = method)
  }
  out
}
