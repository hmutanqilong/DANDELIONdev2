.get_arg_with_alias <- function(current_value, dots, new_name, aliases = NULL, verbose = TRUE) {
  val <- current_value

  if (!is.null(aliases) && length(aliases) > 0L) {
    present_aliases <- aliases[aliases %in% names(dots)]

    if (is.null(val) && length(present_aliases) > 0L) {
      picked <- present_aliases[1]
      val <- dots[[picked]]
      dots[[picked]] <- NULL
      if (isTRUE(verbose)) {
        warning(sprintf("Argument `%s` is deprecated; use `%s` instead.", picked, new_name), call. = FALSE)
      }

      if (length(present_aliases) > 1L) {
        for (extra in present_aliases[-1]) {
          dots[[extra]] <- NULL
        }
        if (isTRUE(verbose)) {
          warning(
            sprintf("Multiple deprecated aliases for `%s` provided; using `%s`.", new_name, picked),
            call. = FALSE
          )
        }
      }
    } else if (!is.null(val) && length(present_aliases) > 0L) {
      for (a in present_aliases) {
        dots[[a]] <- NULL
      }
      if (isTRUE(verbose)) {
        warning(
          sprintf("`%s` provided together with deprecated alias(es) (%s); `%s` takes precedence.",
                  new_name, paste(present_aliases, collapse = ", "), new_name),
          call. = FALSE
        )
      }
    }
  }

  list(value = val, dots = dots)
}

.values_equivalent <- function(x, y) {
  if (is.null(x) && is.null(y)) return(TRUE)
  if (is.null(x) || is.null(y)) return(FALSE)
  isTRUE(all.equal(x, y, check.attributes = FALSE))
}

.get_arg_with_compat <- function(current_value, dots, new_name, aliases = NULL) {
  val <- current_value
  if (is.null(aliases) || length(aliases) == 0L) {
    return(list(value = val, dots = dots))
  }

  present_aliases <- aliases[aliases %in% names(dots)]
  if (length(present_aliases) == 0L) {
    return(list(value = val, dots = dots))
  }

  if (is.null(val)) {
    picked <- present_aliases[1]
    alias_val <- dots[[picked]]

    if (length(present_aliases) > 1L) {
      for (extra in present_aliases[-1]) {
        extra_val <- dots[[extra]]
        if (!.values_equivalent(alias_val, extra_val)) {
          stop(sprintf(
            "Conflicting alias values provided for `%s`: `%s` and `%s` differ.",
            new_name, picked, extra
          ))
        }
      }
    }

    val <- alias_val
    for (a in present_aliases) {
      dots[[a]] <- NULL
    }
    return(list(value = val, dots = dots))
  }

  for (a in present_aliases) {
    alias_val <- dots[[a]]
    if (!.values_equivalent(val, alias_val)) {
      stop(sprintf(
        "Conflicting values for `%s`: `%s` and `%s` differ.",
        new_name, new_name, a
      ))
    }
    dots[[a]] <- NULL
  }

  list(value = val, dots = dots)
}

.abort_removed_aliases <- function(dots, alias_map, call = sys.call()) {
  if (length(alias_map) == 0L) {
    return(invisible(NULL))
  }

  call_names <- names(as.list(call))
  if (length(call_names) > 0L) {
    call_names <- call_names[-1L]
  }
  if (is.null(call_names)) call_names <- character()
  call_names[is.na(call_names)] <- ""
  call_names <- call_names[nzchar(call_names)]

  dot_names <- names(dots)
  if (is.null(dot_names)) dot_names <- character()
  dot_names[is.na(dot_names)] <- ""
  dot_names <- dot_names[nzchar(dot_names)]

  present <- unique(c(call_names, dot_names))
  present <- present[present %in% names(alias_map)]
  if (length(present) == 0L) {
    return(invisible(NULL))
  }

  alias <- present[1]
  replacement <- unname(alias_map[[alias]])
  stop(
    sprintf("Argument '%s' has been removed; use %s instead.", alias, replacement),
    call. = FALSE
  )
}

.warn_unused_dots <- function(dots, fn_name) {
  if (length(dots) > 0L) {
    bad <- names(dots)
    bad[is.na(bad) | !nzchar(bad)] <- "<unnamed>"
    warning(
      sprintf("[%s] Unused arguments in `...`: %s", fn_name, paste(unique(bad), collapse = ", ")),
      call. = FALSE
    )
  }
}

.emit_info <- function(msg, verbose = TRUE) {
  if (isTRUE(verbose)) {
    cat(sprintf("[INFO] %s\n", msg))
  }
  invisible(NULL)
}

.validate_p_trans <- function(p_trans, strict = FALSE) {
  if (is.data.frame(p_trans)) {
    has_bad_col <- vapply(
      p_trans,
      function(x) is.character(x) || is.factor(x),
      logical(1L)
    )
    if (any(has_bad_col)) {
      stop("p_trans must not contain character or factor columns.")
    }
    p_trans <- as.matrix(p_trans)
  }

  if (!is.matrix(p_trans)) {
    stop("p_trans must be a matrix or data.frame.")
  }

  if (is.character(p_trans)) {
    stop("p_trans must not contain character elements.")
  }

  if (!is.numeric(p_trans)) {
    suppressWarnings(storage.mode(p_trans) <- "double")
  }

  if (!is.numeric(p_trans)) {
    stop("p_trans must be a numeric matrix after coercion.")
  }

  suppressWarnings(storage.mode(p_trans) <- "double")

  rn <- rownames(p_trans)
  cn <- colnames(p_trans)

  if (is.null(rn) || any(is.na(rn) | !nzchar(rn))) {
    stop("p_trans must have non-empty row names (mediation target ids).")
  }
  if (is.null(cn) || any(is.na(cn) | !nzchar(cn))) {
    stop("p_trans must have non-empty column names (peripheral candidate ids).")
  }

  na_nan <- is.na(p_trans)
  inf_bad <- is.infinite(p_trans)
  outside_bad <- is.finite(p_trans) & (p_trans < 0 | p_trans > 1)
  bad <- na_nan | inf_bad | outside_bad

  if (any(bad, na.rm = TRUE)) {
    n_na_nan <- sum(na_nan, na.rm = TRUE)
    n_inf <- sum(inf_bad, na.rm = TRUE)
    n_outside <- sum(outside_bad, na.rm = TRUE)
    total_n <- length(p_trans)

    if (isTRUE(strict)) {
      stop(
        sprintf(
          "p_trans has invalid values: NA/NaN = %d, Inf/-Inf = %d, outside [0,1] = %d.",
          n_na_nan, n_inf, n_outside
        )
      )
    }

    if (n_na_nan > 0L && n_inf == 0L && n_outside == 0L) {
      pct_na <- 100 * (n_na_nan / total_n)
      .emit_info(
        sprintf(
          "p_trans contains %.2f%% NA/NaN entries. Invalid entries are set to NA.",
          pct_na
        ),
        verbose = TRUE
      )
    } else {
      msg <- sprintf(
        paste0(
          "p_trans has invalid values: ",
          "NA/NaN = %d, Inf/-Inf = %d, outside [0,1] = %d. ",
          "Invalid entries are set to NA."
        ),
        n_na_nan, n_inf, n_outside
      )
      warning(msg, call. = FALSE)
    }
    p_trans[bad] <- NA_real_
  }

  p_trans
}

.normalize_p_burden <- function(
    p_burden,
    gene_col = "gene_name",
    p_col = "pval",
    strict = FALSE
) {
  if (is.data.frame(p_burden)) {
    if (!all(c(gene_col, p_col) %in% colnames(p_burden))) {
      stop(sprintf("p_burden data.frame must contain columns '%s' and '%s'.", gene_col, p_col))
    }
    genes <- as.character(p_burden[[gene_col]])
    pvals <- suppressWarnings(as.numeric(p_burden[[p_col]]))
  } else if (is.numeric(p_burden) && !is.null(names(p_burden))) {
    genes <- as.character(names(p_burden))
    pvals <- as.numeric(p_burden)
  } else {
    stop("p_burden must be a named numeric vector or a data.frame with gene/p columns.")
  }

  genes <- trimws(genes)
  bad_gene <- is.na(genes) | !nzchar(genes)
  bad_p <- !is.finite(pvals) | pvals < 0 | pvals > 1

  if (any(bad_gene)) {
    msg <- sprintf("p_burden has %d empty/NA gene identifiers.", sum(bad_gene))
    if (isTRUE(strict)) stop(msg)
    warning(msg, call. = FALSE)
  }

  if (any(bad_p)) {
    msg <- sprintf("p_burden has %d invalid p-values.", sum(bad_p))
    if (isTRUE(strict)) stop(msg)
    warning(msg, call. = FALSE)
  }

  keep <- !(bad_gene | bad_p)
  genes <- genes[keep]
  pvals <- pvals[keep]

  dup <- duplicated(genes)
  if (any(dup)) {
    msg <- sprintf("p_burden has duplicated genes (%d duplicates); keeping first occurrence.", sum(dup))
    if (isTRUE(strict)) {
      stop(msg)
    }
    warning(msg, call. = FALSE)
    keep_first <- !dup
    genes <- genes[keep_first]
    pvals <- pvals[keep_first]
  }

  out <- pvals
  names(out) <- genes
  out
}

.normalize_chr <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x <- sub("^chr", "", x, ignore.case = TRUE)
  paste0("chr", x)
}

.normalize_periph_mode <- function(periph_mode, arg_name = "periph_mode") {
  if (is.null(periph_mode) || length(periph_mode) == 0L) {
    stop(sprintf("`%s` must be provided as 'SNP' or 'GENE'.", arg_name))
  }

  mode <- toupper(trimws(as.character(periph_mode[1])))
  if (!nzchar(mode) || is.na(mode) || !(mode %in% c("SNP", "GENE"))) {
    stop(sprintf("`%s` must be either 'SNP' or 'GENE'.", arg_name))
  }

  mode
}

.normalize_ref_table <- function(ref_table, ref_id_col = NULL, strict = TRUE) {
  if (!is.data.frame(ref_table)) {
    stop("gene_info must be a data.frame.")
  }

  required_cols <- c("Chromosome", "start", "end")
  missing_cols <- setdiff(required_cols, colnames(ref_table))
  if (length(missing_cols) > 0L) {
    stop(sprintf("gene_info is missing required columns: %s", paste(missing_cols, collapse = ", ")))
  }

  ref <- as.data.frame(ref_table, stringsAsFactors = FALSE)

  id_like <- intersect(c("gene_name", "gene_ID", "GeneSymbol", "SYMBOL", "ensembl_gene_id"), colnames(ref))
  for (nm in id_like) {
    ref[[nm]] <- trimws(as.character(ref[[nm]]))
  }

  ref$Chromosome <- .normalize_chr(ref$Chromosome)
  ref$start <- suppressWarnings(as.numeric(ref$start))
  ref$end <- suppressWarnings(as.numeric(ref$end))

  bad <- is.na(ref$Chromosome) | !nzchar(ref$Chromosome) |
    !is.finite(ref$start) | !is.finite(ref$end) | ref$start > ref$end

  if (any(bad)) {
    msg <- sprintf("gene_info has %d invalid rows (coordinates/chr).", sum(bad))
    warning(msg, call. = FALSE)
    ref <- ref[!bad, , drop = FALSE]
  }

  if ("type" %in% colnames(ref)) {
    type_vals <- trimws(as.character(ref$type))
    type_lc <- tolower(type_vals)
    allowed <- c("protein_coding", "lincrna", "lncrna")
    unknown <- unique(type_vals[!is.na(type_lc) & nzchar(type_lc) & !(type_lc %in% allowed)])
    if (length(unknown) > 0L) {
      warning(
        sprintf("gene_info$type contains non-standard categories (kept as-is): %s", paste(utils::head(unknown, 8), collapse = ", ")),
        call. = FALSE
      )
    }
  }

  if (!is.null(ref_id_col) && is.character(ref_id_col) && length(ref_id_col) == 1L && nzchar(ref_id_col) &&
      (ref_id_col %in% colnames(ref))) {
    ref_ids <- trimws(as.character(ref[[ref_id_col]]))
    dup <- duplicated(ref_ids) & !is.na(ref_ids) & nzchar(ref_ids)
    if (any(dup)) {
      ref <- ref[!dup, , drop = FALSE]
    }
  }

  ref
}

.validate_ref_id_col <- function(ref_table, ref_id_col) {
  if (is.null(ref_id_col) || !is.character(ref_id_col) || length(ref_id_col) != 1L || !nzchar(ref_id_col)) {
    stop("gene_id_col must be a single non-empty column name.")
  }

  if (!(ref_id_col %in% colnames(ref_table))) {
    stop(sprintf("gene_id_col '%s' not found in gene_info.", ref_id_col))
  }

  x <- trimws(as.character(ref_table[[ref_id_col]]))
  if (all(!nzchar(x) | is.na(x))) {
    stop(sprintf("gene_id_col '%s' has no valid values.", ref_id_col))
  }

  invisible(TRUE)
}

.normalize_snp_info <- function(snp_info, strict = FALSE) {
  if (is.null(snp_info)) {
    stop("snp_info must be provided in SNP mode.")
  }

  req_cols <- c("SNP", "SNPPos", "SNPChr")
  missing_cols <- setdiff(req_cols, colnames(snp_info))
  if (length(missing_cols) > 0L) {
    stop(sprintf("snp_info must contain columns: %s", paste(req_cols, collapse = ", ")))
  }

  out <- as.data.frame(snp_info, stringsAsFactors = FALSE)
  out$SNP <- trimws(as.character(out$SNP))
  out$SNPPos <- suppressWarnings(as.numeric(out$SNPPos))
  out$SNPChr <- .normalize_chr(out$SNPChr)

  bad <- is.na(out$SNP) | !nzchar(out$SNP) |
    !is.finite(out$SNPPos) | is.na(out$SNPChr) | !nzchar(out$SNPChr)

  if (any(bad)) {
    msg <- sprintf("snp_info has %d invalid rows.", sum(bad))
    if (isTRUE(strict)) stop(msg)
    warning(msg, call. = FALSE)
    out <- out[!bad, , drop = FALSE]
  }

  dup <- duplicated(out$SNP)
  if (any(dup)) {
    warning(sprintf("snp_info has duplicated SNP IDs (%d); keeping first occurrence.", sum(dup)), call. = FALSE)
    out <- out[!dup, , drop = FALSE]
  }

  out
}

.normalize_snp_ref <- function(snp_ref, strict = FALSE) {
  .normalize_snp_info(snp_info = snp_ref, strict = strict)
}

.nonnull_prop_est <- function(x, u, sigma) {
  z <- (x - u) / sigma
  xi <- (0:100) / 100
  tmax <- sqrt(log(length(x)))
  tt <- seq(0, tmax, 0.1)

  epsest <- NULL
  for (j in seq_along(tt)) {
    t <- tt[j]
    f <- t * xi
    f <- exp(f^2 / 2)
    w <- 1 - abs(xi)
    co <- numeric(length(xi))

    for (i in seq_along(xi)) {
      co[i] <- mean(cos(t * xi[i] * z))
    }

    epshat <- 1 - sum(w * f * co) / sum(w)
    epsest <- c(epsest, epshat)
  }

  max(epsest)
}

.resolve_parallel_backend <- function(parallel_backend = "auto", n_cores = 1L, show_progress = TRUE) {
  n_cores <- as.integer(n_cores[1])
  if (!is.finite(n_cores) || n_cores < 1L) {
    stop("n_cores must be an integer >= 1.")
  }

  if (n_cores == 1L) {
    return("serial")
  }

  parallel_backend <- match.arg(parallel_backend, c("auto", "mclapply", "psock"))

  if (parallel_backend == "auto") {
    if (.Platform$OS.type == "windows") return("psock")
    if (isTRUE(show_progress) && requireNamespace("pbmcapply", quietly = TRUE)) return("pbmclapply")
    return("mclapply")
  }

  if (parallel_backend == "mclapply" && .Platform$OS.type == "windows") {
    .emit_info("mclapply is unavailable on Windows; falling back to PSOCK.", verbose = TRUE)
    return("psock")
  }

  if (parallel_backend == "mclapply" && isTRUE(show_progress) && requireNamespace("pbmcapply", quietly = TRUE)) {
    return("pbmclapply")
  }

  parallel_backend
}

.make_progress <- function(total, show_progress = TRUE, label = "Progress", verbose = TRUE) {
  total <- as.integer(total)
  if (!isTRUE(show_progress) || total <= 0L) {
    return(list(
      tick = function(n = 1L) invisible(NULL),
      close = function() invisible(NULL)
    ))
  }

  .emit_info(label, verbose = verbose)
  pb <- utils::txtProgressBar(min = 0L, max = total, style = 3L)
  counter <- 0L

  tick_fun <- function(n = 1L) {
    counter <<- min(total, counter + as.integer(n))
    utils::setTxtProgressBar(pb, counter)
    invisible(NULL)
  }

  close_fun <- function() {
    close(pb)
    cat("\n")
    invisible(NULL)
  }

  list(tick = tick_fun, close = close_fun)
}

.run_apply <- function(
    X,
    FUN,
    n_cores = 1L,
    show_progress = TRUE,
    parallel_backend = "auto",
    chunk_size = NULL,
    label = "Running tasks",
    verbose = TRUE
) {
  total <- length(X)
  if (total == 0L) return(vector("list", 0L))

  backend <- .resolve_parallel_backend(
    parallel_backend = parallel_backend,
    n_cores = n_cores,
    show_progress = show_progress
  )

  if (backend == "serial") {
    pb <- .make_progress(total, show_progress, label, verbose = verbose)
    on.exit(pb$close(), add = TRUE)

    out <- vector("list", total)
    for (i in seq_along(X)) {
      out[[i]] <- FUN(X[[i]])
      pb$tick(1L)
    }
    return(out)
  }

  if (backend == "pbmclapply") {
    return(pbmcapply::pbmclapply(
      X = X,
      FUN = FUN,
      mc.cores = as.integer(n_cores),
      mc.preschedule = FALSE,
      ignore.interactive = TRUE
    ))
  }

  if (backend == "mclapply") {
    .emit_info(sprintf("%s with mclapply on %d cores", label, as.integer(n_cores)), verbose = verbose)
    out <- parallel::mclapply(
      X = X,
      FUN = FUN,
      mc.cores = as.integer(n_cores),
      mc.preschedule = FALSE
    )
    .emit_info("mclapply finished", verbose = verbose)
    return(out)
  }

  n_cores <- as.integer(n_cores)
  if (is.null(chunk_size) || !is.finite(chunk_size) || chunk_size < 1L) {
    chunk_size <- max(1L, ceiling(total / (n_cores * 4L)))
  }
  chunk_size <- as.integer(chunk_size)

  chunks <- split(X, ceiling(seq_along(X) / chunk_size))
  cl <- parallel::makeCluster(n_cores, type = "PSOCK")
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterCall(cl, function(paths) {
    .libPaths(paths)
    loadNamespace("DANDELIONdev2")
    NULL
  }, unique(c(dirname(getNamespaceInfo(asNamespace("DANDELIONdev2"), "path")), .libPaths())))

  pb <- .make_progress(total, show_progress, sprintf("%s (PSOCK)", label), verbose = verbose)
  on.exit(pb$close(), add = TRUE)

  out <- vector("list", total)
  offset <- 0L
  for (chunk in chunks) {
    chunk_res <- parallel::parLapplyLB(cl, chunk, FUN)
    n <- length(chunk_res)
    out[(offset + 1L):(offset + n)] <- chunk_res
    offset <- offset + n
    pb$tick(n)
  }

  out
}

.extract_pairs_from_sig <- function(mat_sig_new, mat_p, mat_q = NULL) {
  idx <- which(mat_sig_new != 0, arr.ind = TRUE)
  if (nrow(idx) == 0L) {
    return(data.frame(
      periph_cand = character(),
      med_gene = character(),
      DANDELION_pval = numeric(),
      stringsAsFactors = FALSE
    ))
  }

  periph <- colnames(mat_sig_new)[idx[, "col"]]
  med <- rownames(mat_sig_new)[idx[, "row"]]

  row_idx <- match(med, rownames(mat_p))
  col_idx <- match(periph, colnames(mat_p))
  dact_p <- mat_p[cbind(row_idx, col_idx)]

  pairs <- data.frame(
    periph_cand = periph,
    med_gene = med,
    DANDELION_pval = as.numeric(dact_p),
    stringsAsFactors = FALSE
  )
  if (!is.null(mat_q)) {
    pairs$DANDELION_qvalue <- unname(mat_q[cbind(match(med, rownames(mat_q)), match(periph, colnames(mat_q)))])
  }
  pairs
}

.calculate_burden_groups <- function(gene_pair, burden_threshold, p_col = "burden_pval") {
  if (nrow(gene_pair) == 0L) {
    return(list(sig = character(), nonsig = character()))
  }

  pvals <- as.numeric(gene_pair[[p_col]])
  sig <- unique(gene_pair$med_gene[!is.na(pvals) & pvals < burden_threshold])
  nonsig <- unique(gene_pair$med_gene[!is.na(pvals) & pvals >= burden_threshold])

  list(sig = sig, nonsig = nonsig)
}

.resolve_symbol_col <- function(ref_table, preferred = c("gene_name", "GeneSymbol", "symbol", "SYMBOL")) {
  hit <- preferred[preferred %in% colnames(ref_table)]
  if (length(hit) > 0L) return(hit[1])
  NULL
}

.build_id_to_symbol_map <- function(ref_table, id_col, symbol_col = NULL) {
  if (is.null(symbol_col)) {
    symbol_col <- .resolve_symbol_col(ref_table)
  }
  if (is.null(symbol_col) || !(symbol_col %in% colnames(ref_table))) {
    return(NULL)
  }

  if (!(id_col %in% colnames(ref_table))) return(NULL)

  ids <- as.character(ref_table[[id_col]])
  syms <- as.character(ref_table[[symbol_col]])
  keep <- !is.na(ids) & nzchar(ids) & !is.na(syms) & nzchar(syms)

  ids <- ids[keep]
  syms <- syms[keep]
  dup <- duplicated(ids)
  ids <- ids[!dup]
  syms <- syms[!dup]

  out <- syms
  names(out) <- ids
  out
}

.make_empty_calc_result <- function(
    periph_mode,
    burden_threshold = NA_real_,
    burden_gene_col = NA_character_,
    burden_p_col = NA_character_,
    n_periph_input = 0L,
    n_periph_kept = 0L,
    empty_reason = NULL
) {
  periph_mode <- .normalize_periph_mode(periph_mode, arg_name = "periph_mode")

  empty_pairs <- if (periph_mode == "SNP") {
    data.frame(
      rsid = character(),
      periph_cand = character(),
      med_gene = character(),
      DANDELION_pval = numeric(),
      burden_pval = numeric(),
      stringsAsFactors = FALSE
    )
  } else {
    data.frame(
      periph_cand = character(),
      med_gene = character(),
      DANDELION_pval = numeric(),
      burden_pval = numeric(),
      stringsAsFactors = FALSE
    )
  }

  meta <- list(
    periph_mode = periph_mode,
    calc_fn = if (periph_mode == "SNP") "calc_pair_snp" else "calc_pair_gene",
    burden_threshold = as.numeric(burden_threshold),
    burden_gene_col = as.character(burden_gene_col),
    burden_p_col = as.character(burden_p_col),
    n_periph_input = as.integer(n_periph_input),
    n_periph_kept = as.integer(n_periph_kept),
    timestamp = as.character(Sys.time())
  )
  if (!is.null(empty_reason)) {
    meta$empty_reason <- as.character(empty_reason)
  }

  list(
    pairs_dact = empty_pairs,
    gene_pair = empty_pairs,
    brdn_sig_med_genes = character(),
    brdn_nonsig_med_genes = character(),
    meta = meta
  )
}

.annotate_nearest_tss <- function(rsids, snp_info, ref_table, ref_id_col, show_progress = TRUE) {
  rsids <- unique(as.character(rsids))
  rsids <- rsids[nzchar(rsids)]
  if (length(rsids) == 0L) {
    return(data.frame(
      rsid = character(),
      nearest_anno = character(),
      nearest_dist_bp = numeric(),
      stringsAsFactors = FALSE
    ))
  }

  .validate_ref_id_col(ref_table, ref_id_col)
  snp_info <- .normalize_snp_info(snp_info, strict = FALSE)

  snp_sub <- snp_info[snp_info$SNP %in% rsids, c("SNP", "SNPPos", "SNPChr"), drop = FALSE]
  if (nrow(snp_sub) == 0L) {
    return(data.frame(
      rsid = rsids,
      nearest_anno = NA_character_,
      nearest_dist_bp = NA_real_,
      stringsAsFactors = FALSE
    ))
  }

  ref <- as.data.frame(ref_table, stringsAsFactors = FALSE)
  ref$Chromosome <- .normalize_chr(ref$Chromosome)
  ref$start <- as.numeric(ref$start)
  ref$end <- as.numeric(ref$end)
  ref$anno <- as.character(ref[[ref_id_col]])
  ref <- ref[is.finite(ref$start) & is.finite(ref$end) & !is.na(ref$anno) & nzchar(ref$anno), , drop = FALSE]

  if ("strand" %in% colnames(ref)) {
    strand <- as.character(ref$strand)
    ref$tss <- ifelse(strand %in% c("-", "-1"), ref$end, ref$start)
  } else {
    ref$tss <- ref$start
  }

  out <- data.frame(
    rsid = snp_sub$SNP,
    nearest_anno = NA_character_,
    nearest_dist_bp = NA_real_,
    stringsAsFactors = FALSE
  )

  pb <- .make_progress(nrow(snp_sub), show_progress, "Annotating nearest TSS")
  on.exit(pb$close(), add = TRUE)

  for (i in seq_len(nrow(snp_sub))) {
    chr <- snp_sub$SNPChr[i]
    pos <- snp_sub$SNPPos[i]

    ref_chr <- ref[ref$Chromosome == chr, c("anno", "tss"), drop = FALSE]
    if (nrow(ref_chr) == 0L) {
      pb$tick(1L)
      next
    }

    dist <- abs(ref_chr$tss - pos)
    min_dist <- min(dist)
    pick <- which(dist == min_dist)
    anns <- sort(unique(ref_chr$anno[pick]))

    out$nearest_anno[i] <- anns[1]
    out$nearest_dist_bp[i] <- min_dist

    pb$tick(1L)
  }

  # restore order by input rsids
  out <- out[match(rsids, out$rsid), , drop = FALSE]
  out$rsid <- rsids
  out
}

.collapse_gene_regions <- function(
    gene_pair,
    ref_table,
    ref_id_col,
    anno_col = "periph_anno",
    show_progress = TRUE,
    window = 5e5
) {
  if (!is.data.frame(gene_pair) || nrow(gene_pair) == 0L) {
    return(gene_pair)
  }

  .validate_ref_id_col(ref_table, ref_id_col)

  required <- c(ref_id_col, "Chromosome", "start", "end")
  if (!all(required %in% colnames(ref_table))) {
    stop(sprintf("gene_info must contain columns: %s", paste(required, collapse = ", ")))
  }
  if (!(anno_col %in% colnames(gene_pair))) {
    stop(sprintf("gene_pair must contain annotation column '%s'.", anno_col))
  }

  out <- gene_pair
  out$region <- out[[anno_col]]

  ref <- as.data.frame(ref_table, stringsAsFactors = FALSE)
  ref$Chromosome <- .normalize_chr(ref$Chromosome)
  ref$start <- as.numeric(ref$start)
  ref$end <- as.numeric(ref$end)
  ref$.ref_id <- as.character(ref[[ref_id_col]])

  ref <- ref[
    is.finite(ref$start) & is.finite(ref$end) & !is.na(ref$.ref_id) & nzchar(ref$.ref_id),
    c(".ref_id", "Chromosome", "start", "end"),
    drop = FALSE
  ]
  ref <- ref[!duplicated(ref$.ref_id), , drop = FALSE]

  anno_ids <- unique(as.character(out[[anno_col]]))
  anno_ids <- anno_ids[nzchar(anno_ids)]
  ref.subset <- ref[ref$.ref_id %in% anno_ids, , drop = FALSE]
  if (nrow(ref.subset) == 0L) {
    return(out)
  }

  chr_counts <- table(ref.subset$Chromosome)
  chr_list <- names(chr_counts[chr_counts >= 2L])
  if (length(chr_list) == 0L) {
    return(out)
  }

  pb <- .make_progress(length(chr_list), show_progress, "Collapsing peripheral loci")
  on.exit(pb$close(), add = TRUE)

  for (chr in chr_list) {
    ref_chr <- ref.subset[ref.subset$Chromosome == chr, , drop = FALSE]
    ref_chr <- ref_chr[order(ref_chr$start), , drop = FALSE]
    # Extend the region's right edge; nested genes must not shorten it.
    region_id <- 1L
    current_end <- ref_chr$end[1L]
    ref_chr$region_id <- rep(region_id, nrow(ref_chr))
    for (i in seq.int(2L, nrow(ref_chr))) {
      if (ref_chr$start[i] <= current_end + window) {
        current_end <- max(current_end, ref_chr$end[i])
      } else {
        region_id <- region_id + 1L
        current_end <- ref_chr$end[i]
      }
      ref_chr$region_id[i] <- region_id
    }


    for (rid in unique(ref_chr$region_id)) {
      genes <- sort(unique(ref_chr$.ref_id[ref_chr$region_id == rid]))
      label <- paste(genes, collapse = "|")
      out$region[out[[anno_col]] %in% genes] <- label
    }

    pb$tick(1L)
  }

  out
}
