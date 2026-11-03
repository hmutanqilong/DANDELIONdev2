#' Identify significant mediation targets
#'
#' `med_gene()` performs the first step of the DANDELION workflow by scanning
#' distal-to-proximal association signals and identifying candidate mediation
#' targets associated with each peripheral candidate.
#'
#' @details
#' `med_gene()` takes a trans-association p-value matrix (`p_trans`) together
#' with gene-level burden statistics (`p_burden`) and evaluates candidate
#' distal-to-proximal relationships under either SNP mode or GENE mode. In SNP
#' mode, peripheral candidates are variants and nearby genes within the
#' specified cis-exclusion window are removed before testing. In GENE mode,
#' peripheral candidates are genes and nearby genes around the peripheral gene
#' are excluded in the same way.
#'
#' The function performs preflight consistency checks before the mediation scan,
#' reports non-fatal input issues through `[INFO]` messages, and stops when
#' required overlaps are completely absent. The main output consists of a binary
#' significance matrix (`mat.sig`), the method-specific score matrix
#' (`mat.p`), and the retained peripheral candidates with at least one
#' significant mediation target.
#'
#' @param p_trans A matrix of p-values for distal-to-proximal associations,
#'   where rows represent candidate disease proximal genes (`med_gene`) and
#'   columns represent candidate disease distal genes or variants
#'   (`periph_candidates`). Each entry gives the p-value for a potential trans
#'   effect from a `periph_candidate` to a `med_gene`.
#' @param p_burden A data frame or named numeric vector of p-values for
#'   associations between candidate disease proximal genes (`med_gene`) and the
#'   trait. If a data frame is supplied, `burden_gene_col` and `burden_p_col`
#'   must be specified to identify the gene and p-value columns. If a named
#'   numeric vector is supplied, no additional column specification is required.
#' @param gene_info A data frame containing genomic coordinates and identifiers
#'   for candidate genes. It is used to match `med_gene` and, in GENE mode,
#'   `periph_candidates`, and to provide genomic positions for cis filtering and
#'   downstream annotation. At minimum, it must contain `Chromosome`, `start`,
#'   `end`, and the column specified by `gene_id_col`.
#' @param gene_id_col The column name in `gene_info` used as the primary gene
#'   identifier for matching genes in `p_trans` and `p_burden`, and in GENE
#'   mode also for matching `periph_candidates`.
#' @param periph_candidates A character vector of candidate peripheral genes or
#'   variants to be tested in the mediation scan, with the candidate type
#'   specified by `periph_mode`. These identifiers are expected to correspond to
#'   the column names of `p_trans`; candidates not present in `p_trans` will be
#'   excluded during preprocessing.
#' @param periph_mode Specifies the type of peripheral candidates. Set to
#'   `"SNP"` when `periph_candidates` are variants, or `"GENE"` when they are
#'   genes.
#' @param method Statistical method: default DACT retains legacy output; MDACT
#'   uses HDMT proportions and composite-null calibration before per-exposure qvalue.
#'   MDACT requires the optional HDMT package (>= 1.0.5).
#' @param target_fdr Threshold applied to q-values calculated separately for
#'   each peripheral candidate using `qvalue::qvalue()`. Pairs with q-value
#'   less than or equal to this threshold pass the mediation scan. The default
#'   is `0.1`. This is separate from the burden threshold in `calc_pair()`.
#' @param dist The cis-exclusion distance, in base pairs, used to remove nearby
#'   genes from the mediation scan so that only distal candidates are tested. In
#'   SNP mode, genes within `dist` of the SNP are excluded; in GENE mode, genes
#'   within `dist` of the peripheral gene are excluded.
#' @param snp_info A data frame containing SNP identifiers and genomic
#'   positions, required when `periph_mode = "SNP"`. It is used to match
#'   `periph_candidates` to genomic coordinates and to define the cis-exclusion
#'   window in SNP mode. At minimum, it must contain `SNP`, `SNPChr`, and
#'   `SNPPos`. The `SNPChr` column should encode chromosome labels and may be
#'   provided either with or without the `chr` prefix; values are normalized
#'   internally to `chr` format.
#' @param n_cores The number of CPU cores used for the mediation scan. Set to
#'   `1` for serial execution.
#' @param show_progress Logical; whether to display progress information during
#'   mediation scanning and other workflow steps.
#' @param burden_gene_col The column name in `p_burden` that contains gene
#'   identifiers, used only when `p_burden` is supplied as a data frame. These
#'   identifiers should match the ID space defined by `gene_id_col`.
#' @param burden_p_col The column name in `p_burden` that contains burden
#'   association p-values, used only when `p_burden` is supplied as a data
#'   frame.
#' @param parallel_backend The parallel backend used for the mediation scan.
#'   Supported options are `"auto"`, `"mclapply"`, and `"psock"`. The default
#'   is `"auto"`.
#' @param chunk_size Optional chunk size used for PSOCK-based execution. If
#'   `NULL`, a default chunking strategy is applied internally.
#' @param verbose Logical; whether to print informative runtime messages,
#'   including preflight checks, scan summaries, and other non-error status
#'   updates.
#' @param ... Unused arguments. Legacy aliases are no longer supported and now error when supplied.
#'
#' @return A list with the following components:
#' - `periph_candidate`: a character vector of peripheral candidates with at
#'   least one significant mediation target.
#' - `mat.sig`: a binary matrix indicating whether each distal-to-proximal pair
#'   passes the mediation significance threshold.
#' - `mat.p`: a numeric matrix of legacy DACT values, or uncalibrated joint
#'   scores when `method = "MDACT"`, for the tested distal-to-proximal pairs.
#'
#' MDACT additionally returns `mat.p_calibrated` (calibrated P-values), `mat.q`
#' (per-exposure q-values), `method`, and `diagnostics`. Full matrices retain
#' nonsignificant tests and use `NA` for untested or failed cells. Diagnostics
#' record null proportions, qvalue status and pi0, CDF repairs, and warnings.
#'
#' @section MDACT calibration:
#' The default `method = "DACT"` retains the existing calculations and output.
#' For `method = "MDACT"`, `HDMT::null_estimation()` estimates the three
#' component-null proportions. The M-DACT composite-null CDF calibrates the
#' joint score before the existing per-exposure `qvalue::qvalue()` procedure.
#' Only HDMT's proportion estimator is used. The implementation uses analytic
#' integrals and empirical marginal averages; finite-sample CDF decreases are
#' repaired with a bounded cumulative maximum and recorded in diagnostics.
#' Estimation failures warn and produce no discoveries for that exposure.
#' DPG counts deduplicate selected target genes; there is no separate gene-level
#' multiple-testing step. See [update_fdr()] to change thresholds on saved fits.
#'
#' @references
#' Yang, H., Liu, Z., Wang, R., Lai, E.-Y., Schwartz, J., Baccarelli, A. A.,
#' Huang, Y.-T., and Lin, X. (2025). Causal Mediation Analysis for Integrating
#' Exposure, Genomic, and Phenotype Data. Annual Review of Statistics and Its
#' Application, 12, 337-360. \doi{10.1146/annurev-statistics-040622-031653}.
#' M-DACT is described in Section 3.2.3, equations 7-8.
#'
#' Dai, J. Y., Stanford, J. L., and LeBlanc, M. (2022). A Multiple-Testing
#' Procedure for High-Dimensional Mediation Hypotheses. Journal of the American
#' Statistical Association, 117(537), 198-213.
#' \doi{10.1080/01621459.2020.1765785}. Source of the HDMT proportion estimator.
#'
#' @seealso [dandelion()], [update_fdr()]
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
#' }
#' @export
med_gene <- function(
    p_trans = NULL,
    p_burden = NULL,
    gene_info = NULL,
    gene_id_col = NULL,
    periph_candidates = NULL,
    periph_mode = c("SNP", "GENE"),
    target_fdr = 0.1,
    dist = 5e6,
    snp_info = NULL,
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
  if (!exists(".validate_p_trans", mode = "function")) {
    stop("Internal helper functions are unavailable; reinstall DANDELIONdev2.")
  }

  method <- match.arg(method)
  if (method == "MDACT" && !requireNamespace("HDMT", quietly = TRUE)) {
    stop("method = MDACT requires the HDMT package (>= 1.0.5).")
  }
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

  .warn_unused_dots(dots, "med_gene")

  if (is.null(p_trans) || is.null(p_burden) || is.null(gene_info) || is.null(gene_id_col)) {
    stop("med_gene requires p_trans, p_burden, gene_info, and gene_id_col.")
  }

  periph_mode <- .normalize_periph_mode(periph_mode, arg_name = "periph_mode")

  if (!is.numeric(target_fdr) || length(target_fdr) != 1L || !is.finite(target_fdr) ||
      target_fdr <= 0 || target_fdr >= 1) {
    stop("target_fdr must be a single numeric value in (0, 1).")
  }
  if (!is.numeric(dist) || length(dist) != 1L || !is.finite(dist) || dist <= 0) {
    stop("dist must be a single positive number.")
  }
  n_cores <- as.integer(n_cores[1])
  if (!is.finite(n_cores) || n_cores < 1L) {
    stop("n_cores must be an integer >= 1.")
  }

  parallel_backend <- match.arg(as.character(parallel_backend[1]), c("auto", "mclapply", "psock"))

  p_trans <- .validate_p_trans(p_trans)
  p_burden_vec <- .normalize_p_burden(
    p_burden = p_burden,
    gene_col = burden_gene_col,
    p_col = burden_p_col
  )
  ref_table_norm <- .normalize_ref_table(gene_info, ref_id_col = gene_id_col)
  .validate_ref_id_col(ref_table_norm, gene_id_col)

  if (is.null(periph_candidates)) {
    periph_candidates <- colnames(p_trans)
    .emit_info("periph_candidates is NULL; using all p_trans columns as candidates.", verbose = verbose)
  }
  periph_candidates <- unique(as.character(periph_candidates))
  periph_candidates <- periph_candidates[nzchar(periph_candidates)]
  periph_candidates_input_n <- length(periph_candidates)
  if (length(periph_candidates) == 0L) {
    stop("periph_candidates is empty after preprocessing.")
  }

  missing_periph <- setdiff(periph_candidates, colnames(p_trans))
  if (length(missing_periph) > 0L) {
    msg <- sprintf(
      "periph_candidates has %d entries not found in p_trans columns. Example: %s",
      length(missing_periph),
      paste(utils::head(missing_periph, 5), collapse = ", ")
    )
    .emit_info(msg, verbose = verbose)
    periph_candidates <- intersect(periph_candidates, colnames(p_trans))
  }
  if (length(periph_candidates) == 0L) {
    stop("No valid periph_candidates remain after matching p_trans columns.")
  }

  # ---- Preflight Quick Check (no mutation) ----
  # Validate overlap/consistency only; do not alter downstream analysis objects.
  preflight_info <- FALSE
  if (length(periph_candidates) < periph_candidates_input_n) {
    preflight_info <- TRUE
    .emit_info(
      sprintf(
        "Preflight: periph_candidates retained after matching p_trans columns: %d/%d. Downstream analysis uses retained candidates only.",
        length(periph_candidates), periph_candidates_input_n
      ),
      verbose = verbose
    )
  }

  snp_info_preflight <- NULL

  r_ids <- unique(trimws(as.character(rownames(p_trans))))
  r_ids <- r_ids[!is.na(r_ids) & nzchar(r_ids)]
  b_ids <- unique(trimws(as.character(names(p_burden_vec))))
  b_ids <- b_ids[!is.na(b_ids) & nzchar(b_ids)]
  c_ids <- unique(trimws(as.character(colnames(p_trans))))
  c_ids <- c_ids[!is.na(c_ids) & nzchar(c_ids)]
  p_ids <- unique(trimws(as.character(periph_candidates)))
  p_ids <- p_ids[!is.na(p_ids) & nzchar(p_ids)]
  g_ids <- unique(trimws(as.character(ref_table_norm[[gene_id_col]])))
  g_ids <- g_ids[!is.na(g_ids) & nzchar(g_ids)]

  i_rb <- intersect(r_ids, b_ids)
  if (length(i_rb) == 0L) {
    stop("Preflight check failed: no overlap between rownames(p_trans) and names(p_burden).")
  }

  i_cp <- intersect(c_ids, p_ids)
  if (length(i_cp) == 0L) {
    stop("Preflight check failed: no overlap between colnames(p_trans) and periph_candidates.")
  }

  i_med <- intersect(g_ids, i_rb)
  if (length(i_med) == 0L) {
    stop("Preflight check failed: gene_info[[gene_id_col]] has no overlap with rownames(p_trans) intersect names(p_burden).")
  }

  miss_med_geneinfo <- setdiff(i_rb, g_ids)
  if (length(miss_med_geneinfo) > 0L) {
    preflight_info <- TRUE
    .emit_info(
      sprintf(
        "Preflight: %d med-side IDs are absent from gene_info[[gene_id_col]]. Example: %s",
        length(miss_med_geneinfo),
        paste(utils::head(miss_med_geneinfo, 5), collapse = ", ")
      ),
      verbose = verbose
    )
  }

  if (periph_mode == "GENE") {
    i_per <- intersect(g_ids, i_cp)
    if (length(i_per) == 0L) {
      stop("Preflight check failed: gene_info[[gene_id_col]] has no overlap with colnames(p_trans) intersect periph_candidates in GENE mode.")
    }

    miss_per_geneinfo <- setdiff(i_cp, g_ids)
    if (length(miss_per_geneinfo) > 0L) {
      preflight_info <- TRUE
      .emit_info(
        sprintf(
          "Preflight: %d periph-side IDs are absent from gene_info[[gene_id_col]] in GENE mode and may be skipped later. Example: %s",
          length(miss_per_geneinfo),
          paste(utils::head(miss_per_geneinfo, 5), collapse = ", ")
        ),
        verbose = verbose
      )
    }
  } else {
    snp_info_preflight <- .normalize_snp_info(snp_info)
    s_ids <- unique(trimws(as.character(snp_info_preflight$SNP)))
    s_ids <- s_ids[!is.na(s_ids) & nzchar(s_ids)]
    i_snp <- intersect(s_ids, i_cp)
    if (length(i_snp) == 0L) {
      stop("Preflight check failed: no overlap between snp_info$SNP and colnames(p_trans) intersect periph_candidates in SNP mode.")
    }
  }
  if (!preflight_info) {
    .emit_info("Preflight passed.", verbose = verbose)
  }
  # ---- End Preflight Quick Check ----

  p_trans_sub <- p_trans[, periph_candidates, drop = FALSE]

  common_med <- intersect(rownames(p_trans_sub), names(p_burden_vec))
  common_med <- intersect(common_med, as.character(ref_table_norm[[gene_id_col]]))
  if (length(common_med) == 0L) {
    stop("No overlapping identifiers across p_trans rows, p_burden names, and gene_info[[gene_id_col]].")
  }

  p_trans_new <- p_trans_sub[common_med, , drop = FALSE]
  p_burden_new <- p_burden_vec[common_med]

  row_order <- match(names(p_burden_new), rownames(p_trans_new))
  p_trans_new <- p_trans_new[row_order, , drop = FALSE]

  common_med <- rownames(p_trans_new)

  if (periph_mode == "SNP") {
    if (is.null(snp_info_preflight)) {
      snp_info_norm <- .normalize_snp_info(snp_info)
    } else {
      snp_info_norm <- snp_info_preflight
    }
    missing_snp <- setdiff(colnames(p_trans_new), snp_info_norm$SNP)

    if (length(missing_snp) > 0L) {
      msg <- sprintf(
        "%d candidate SNPs are missing in snp_info. Example: %s. They will be dropped.",
        length(missing_snp),
        paste(utils::head(missing_snp, 5), collapse = ", ")
      )
      .emit_info(msg, verbose = verbose)
    }

    keep_snp <- intersect(colnames(p_trans_new), snp_info_norm$SNP)
    if (length(keep_snp) == 0L) {
      stop("No overlapping SNPs between p_trans columns and snp_info$SNP.")
    }
    p_trans_new <- p_trans_new[, keep_snp, drop = FALSE]
  } else {
    snp_info_norm <- NULL
  }

  mat_sig <- matrix(0L, nrow = nrow(p_trans_new), ncol = ncol(p_trans_new))
  rownames(mat_sig) <- rownames(p_trans_new)
  colnames(mat_sig) <- colnames(p_trans_new)

  mat_p <- matrix(NA_real_, nrow = nrow(p_trans_new), ncol = ncol(p_trans_new))
  rownames(mat_p) <- rownames(p_trans_new)
  colnames(mat_p) <- colnames(p_trans_new)

  run_single_gene <- function(i) {
    cand_gene <- colnames(p_trans_new)[i]
    pos_info <- ref_table_norm[as.character(ref_table_norm[[gene_id_col]]) == cand_gene, , drop = FALSE]
    if (nrow(pos_info) == 0L) return(NULL)

    start_pos <- pos_info$start[1]
    end_pos <- pos_info$end[1]
    chr <- pos_info$Chromosome[1]

    start_critical <- start_pos - dist
    end_critical <- end_pos + dist

    target_genes <- ref_table_norm[ref_table_norm$Chromosome == chr, c(gene_id_col, "start", "end"), drop = FALSE]
    loc <- which(
      (target_genes$start > start_critical & target_genes$start < end_critical) |
        (target_genes$end > start_critical & target_genes$end < end_critical) |
        (target_genes$start <= start_critical & target_genes$end >= end_critical)
    )

    gene_cis <- as.character(target_genes[[gene_id_col]][loc])
    gene_trans <- setdiff(common_med, gene_cis)
    if (length(gene_trans) == 0L) return(NULL)

    row_idx <- match(gene_trans, rownames(p_trans_new))
    p_a <- p_trans_new[row_idx, i]
    p_b <- p_burden_new[row_idx]

    # Refactor default path:
    # Filter non-finite pairs with a shared mask so row_idx/p_a/p_b stay aligned.
    cc <- is.finite(p_a) & is.finite(p_b)
    if (!any(cc)) return(NULL)
    row_idx <- row_idx[cc]
    p_a <- p_a[cc]
    p_b <- p_b[cc]

    # Legacy path record (original DANDELION behavior):
    # do not pre-filter non-finite pairs, and let pi0 step fail to NULL.
    # p_a <- p_trans_new[row_idx, i]
    # p_b <- p_burden_new[row_idx]

    if (method == "MDACT") {
      return(.mdact_exposure(colnames(p_trans_new)[i], row_idx, p_a, p_b,
                             nrow(p_trans_new), target_fdr))
    }

    if (length(p_a) < 2L) return(NULL)

    # Keep endpoint P-values inside (0, 1) for finite normal quantiles.
    p_a[p_a == 0] <- .Machine$double.xmin
    p_b[p_b == 0] <- .Machine$double.xmin
    p_a[p_a == 1] <- 1 - 1e-15
    p_b[p_b == 1] <- 1 - 1e-15

    Z_a <- stats::qnorm(p_a, lower.tail = FALSE)
    Z_b <- stats::qnorm(p_b, lower.tail = FALSE)
    pi0a <- 1 - .nonnull_prop_est(Z_a, 0, 1)
    pi0b <- 1 - .nonnull_prop_est(Z_b, 0, 1)

    if (any(is.na(c(pi0a, pi0b))) || pi0a < 0 || pi0b < 0) return(NULL)

    pi0a <- min(pi0a, 1)
    pi0b <- min(pi0b, 1)

    p3 <- (pmax(p_a, p_b))^2
    wg1 <- pi0a * (1 - pi0b)
    wg2 <- (1 - pi0a) * pi0b
    wg3 <- pi0a * pi0b
    wg_sum <- wg1 + wg2 + wg3
    if (is.na(wg_sum) || wg_sum <= 0) return(NULL)
    wg_std <- c(wg1, wg2, wg3) / wg_sum

    p_dact <- wg_std[1] * p_a + wg_std[2] * p_b + wg_std[3] * p3

    s <- try(qvalue::qvalue(p_dact, lfdr.out = FALSE), silent = TRUE)
    if (inherits(s, "try-error")) {
      s <- try(qvalue::qvalue(p_dact, pi0 = 1, lfdr.out = FALSE), silent = TRUE)
      if (inherits(s, "try-error")) return(NULL)
    }

    q_dact <- s$qvalues

    vec_sig <- integer(nrow(p_trans_new))
    sig_idx <- which(q_dact <= target_fdr)
    if (length(sig_idx) > 0L) {
      vec_sig[row_idx[sig_idx]] <- 1L
    }

    vec_p <- rep(NA_real_, nrow(p_trans_new))
    vec_p[row_idx] <- p_dact

    list(id = cand_gene, sig_vec = vec_sig, p_vec = vec_p)
  }

  run_single_snp <- function(i) {
    cand_snp <- colnames(p_trans_new)[i]
    pos_info <- snp_info_norm[snp_info_norm$SNP == cand_snp, , drop = FALSE]
    if (nrow(pos_info) == 0L) return(NULL)

    start_pos <- pos_info$SNPPos[1]
    end_pos <- pos_info$SNPPos[1]
    chr <- pos_info$SNPChr[1]

    start_critical <- start_pos - dist
    end_critical <- end_pos + dist

    target_genes <- ref_table_norm[ref_table_norm$Chromosome == chr, c(gene_id_col, "start", "end"), drop = FALSE]
    loc <- which(
      (target_genes$start > start_critical & target_genes$start < end_critical) |
        (target_genes$end > start_critical & target_genes$end < end_critical) |
        (target_genes$start <= start_critical & target_genes$end >= end_critical)
    )

    gene_cis <- as.character(target_genes[[gene_id_col]][loc])
    gene_trans <- setdiff(common_med, gene_cis)
    if (length(gene_trans) == 0L) return(NULL)

    row_idx <- match(gene_trans, rownames(p_trans_new))
    p_a <- p_trans_new[row_idx, i]
    p_b <- p_burden_new[row_idx]

    # Refactor default path:
    # Filter non-finite pairs with a shared mask so row_idx/p_a/p_b stay aligned.
    cc <- is.finite(p_a) & is.finite(p_b)
    if (!any(cc)) return(NULL)
    row_idx <- row_idx[cc]
    p_a <- p_a[cc]
    p_b <- p_b[cc]

    # Legacy path record (original DANDELION behavior):
    # do not pre-filter non-finite pairs, and let pi0 step fail to NULL.
    # p_a <- p_trans_new[row_idx, i]
    # p_b <- p_burden_new[row_idx]

    if (method == "MDACT") {
      return(.mdact_exposure(colnames(p_trans_new)[i], row_idx, p_a, p_b,
                             nrow(p_trans_new), target_fdr))
    }

    if (length(p_a) < 2L) return(NULL)

    # Keep endpoint P-values inside (0, 1) for finite normal quantiles.
    p_a[p_a == 0] <- .Machine$double.xmin
    p_b[p_b == 0] <- .Machine$double.xmin
    p_a[p_a == 1] <- 1 - 1e-15
    p_b[p_b == 1] <- 1 - 1e-15

    Z_a <- stats::qnorm(p_a, lower.tail = FALSE)
    Z_b <- stats::qnorm(p_b, lower.tail = FALSE)
    pi0a <- 1 - .nonnull_prop_est(Z_a, 0, 1)
    pi0b <- 1 - .nonnull_prop_est(Z_b, 0, 1)

    if (any(is.na(c(pi0a, pi0b))) || pi0a < 0 || pi0b < 0) return(NULL)

    pi0a <- min(pi0a, 1)
    pi0b <- min(pi0b, 1)

    p3 <- (pmax(p_a, p_b))^2
    wg1 <- pi0a * (1 - pi0b)
    wg2 <- (1 - pi0a) * pi0b
    wg3 <- pi0a * pi0b
    wg_sum <- wg1 + wg2 + wg3
    if (is.na(wg_sum) || wg_sum <= 0) return(NULL)
    wg_std <- c(wg1, wg2, wg3) / wg_sum

    p_dact <- wg_std[1] * p_a + wg_std[2] * p_b + wg_std[3] * p3

    s <- try(qvalue::qvalue(p_dact, lfdr.out = FALSE), silent = TRUE)
    if (inherits(s, "try-error")) {
      s <- try(qvalue::qvalue(p_dact, pi0 = 1, lfdr.out = FALSE), silent = TRUE)
      if (inherits(s, "try-error")) return(NULL)
    }

    q_dact <- s$qvalues

    vec_sig <- integer(nrow(p_trans_new))
    sig_idx <- which(q_dact <= target_fdr)
    if (length(sig_idx) > 0L) {
      vec_sig[row_idx[sig_idx]] <- 1L
    }

    vec_p <- rep(NA_real_, nrow(p_trans_new))
    vec_p[row_idx] <- p_dact

    list(id = cand_snp, sig_vec = vec_sig, p_vec = vec_p)
  }

  M <- ncol(p_trans_new)
  index_vec <- seq_len(M)
  worker <- if (periph_mode == "GENE") run_single_gene else run_single_snp
  label <- if (periph_mode == "GENE") sprintf("%s for %d genes", method, M) else sprintf("%s for %d SNPs", method, M)
  .emit_info(
    if (periph_mode == "GENE") {
      sprintf("Scanning %d peripheral gene candidates.", M)
    } else {
      sprintf("Scanning %d peripheral SNP candidates.", M)
    },
    verbose = verbose
  )

  results <- .run_apply(
    X = index_vec,
    FUN = worker,
    n_cores = n_cores,
    show_progress = show_progress,
    parallel_backend = parallel_backend,
    chunk_size = chunk_size,
    label = label,
    verbose = verbose
  )

  if (method == "MDACT") {
    mat_q <- mat_calibrated <- mat_p
    diagnostics <- lapply(colnames(mat_p), .mdact_diagnostic)
    names(diagnostics) <- colnames(mat_p)
  }
  periph_candidate <- character()
  for (res in results) {
    if (!is.null(res)) {
      if (method == "MDACT") {
        diagnostics[[res$id]] <- res$diagnostic
        if (res$diagnostic$status == "failed") next
        mat_q[, res$id] <- res$q_vec
        mat_calibrated[, res$id] <- res$calibrated_vec
      }
      periph_candidate <- c(periph_candidate, res$id)
      mat_sig[, res$id] <- res$sig_vec
      mat_p[, res$id] <- res$p_vec
    }
  }

  if (isTRUE(verbose)) {
    if (periph_mode == "GENE") {
      .emit_info(sprintf("Detected peripheral gene candidates: %d", length(periph_candidate)), verbose = verbose)
    } else {
      .emit_info(sprintf("Detected peripheral SNP candidates: %d", length(periph_candidate)), verbose = verbose)
    }
  }

  out <- list(periph_candidate = periph_candidate, mat.sig = mat_sig, mat.p = mat_p)
  if (method == "MDACT") {
    out$mat.p_calibrated <- mat_calibrated
    out$mat.q <- mat_q
    out$method <- method
    out$diagnostics <- do.call(rbind, unname(diagnostics))
    failed <- out$diagnostics$exposure[out$diagnostics$status == "failed"]
    if (length(failed)) warning(sprintf("MDACT failed for %d exposures; see med_result$diagnostics. Examples: %s",
      length(failed), paste(utils::head(failed, 5L), collapse = ", ")), call. = FALSE)
  }
  out
}

 #' Summarize significant SNP-to-mediator pairs
 #'
 #' Extract pair-level summaries from the SNP-mode output of `med_gene()`.
 #'
 #' @inheritParams calc_pair
 #'
 #' @return A list containing pair-level tables and summary metadata in SNP mode.
 #' @export
calc_pair_snp <- function(
    mat_sig = NULL,
    mat_p = NULL,
    p_burden = NULL,
    periph_candidates = NULL,
    burden_threshold = 1e-5,
    burden_gene_col = "gene_name",
    burden_p_col = "pval",
    show_progress = TRUE,
    verbose = TRUE,
    mat_q = NULL,
    ...
) {
  if (!is.null(mat_q)) .validate_mat_q(mat_q, mat_p)
  dots <- list(...)

  .abort_removed_aliases(dots, c(
    "mat.sig" = "'mat_sig'",
    "mat.p" = "'mat_p'",
    "p.burden" = "'p_burden'",
    "p.wes" = "'p_burden'",
    "p_wes" = "'p_burden'",
    "periph_cand" = "'periph_candidates'",
    "periph.list" = "'periph_candidates'",
    "gene1" = "'periph_candidates'",
    "gene1.list" = "'periph_candidates'",
    "candidate" = "'periph_candidates'",
    "burden_thres" = "'burden_threshold'",
    "p.burden.gene.col" = "'burden_gene_col'",
    "p.burden.p.col" = "'burden_p_col'",
    "show.progress" = "'show_progress'",
    "snp.map" = "'annotation_snp(cis_gene_anno = ...)'",
    "ref.table" = "'annotation_snp(gene_info = ...)'"
  ), call = sys.call())

  .warn_unused_dots(dots, "calc_pair_snp")

  if (is.null(mat_sig) || is.null(mat_p) || is.null(p_burden) || is.null(periph_candidates)) {
    stop("calc_pair_snp requires mat_sig, mat_p, p_burden, and periph_candidates.")
  }

  if (!is.matrix(mat_sig) || !is.matrix(mat_p)) {
    stop("mat_sig and mat_p must both be matrices.")
  }
  if (is.null(rownames(mat_sig)) || is.null(colnames(mat_sig))) {
    stop("mat_sig must include row and column names.")
  }
  if (is.null(rownames(mat_p)) || is.null(colnames(mat_p))) {
    stop("mat_p must include row and column names.")
  }

  if (!is.numeric(burden_threshold) || length(burden_threshold) != 1L || !is.finite(burden_threshold) ||
      burden_threshold <= 0 || burden_threshold >= 1) {
    stop("burden_threshold must be a single numeric value in (0,1).")
  }

  p_burden_vec <- .normalize_p_burden(
    p_burden = p_burden,
    gene_col = burden_gene_col,
    p_col = burden_p_col
  )

  periph_candidates <- unique(as.character(periph_candidates))
  periph_candidates <- periph_candidates[nzchar(periph_candidates)]
  n_periph_input <- length(periph_candidates)

  missing_periph <- setdiff(periph_candidates, colnames(mat_sig))
  if (length(missing_periph) > 0L) {
    msg <- sprintf(
      "%d peripheral candidates are missing in mat_sig columns. Example: %s",
      length(missing_periph),
      paste(utils::head(missing_periph, 5), collapse = ", ")
    )
    warning(msg, call. = FALSE)
    periph_candidates <- intersect(periph_candidates, colnames(mat_sig))
  }
  n_periph_kept <- length(periph_candidates)

  meta <- list(
    periph_mode = "SNP",
    calc_fn = "calc_pair_snp",
    burden_threshold = as.numeric(burden_threshold),
    burden_gene_col = as.character(burden_gene_col),
    burden_p_col = as.character(burden_p_col),
    n_periph_input = as.integer(n_periph_input),
    n_periph_kept = as.integer(n_periph_kept),
    timestamp = as.character(Sys.time())
  )

  empty_pairs <- data.frame(
    rsid = character(),
    periph_cand = character(),
    med_gene = character(),
    DANDELION_pval = numeric(),
    burden_pval = numeric(),
    stringsAsFactors = FALSE
  )

  if (!is.null(mat_q)) empty_pairs$DANDELION_qvalue <- numeric()

  if (length(periph_candidates) == 0L) {
    stop("No overlapping periph_candidates with mat_sig columns after filtering.")
  }

  mat_sig_new <- mat_sig[, periph_candidates, drop = FALSE]
  row_keep <- rowSums(mat_sig_new != 0, na.rm = TRUE) != 0
  col_keep <- colSums(mat_sig_new != 0, na.rm = TRUE) != 0
  mat_sig_new <- mat_sig_new[row_keep, col_keep, drop = FALSE]

  if (nrow(mat_sig_new) == 0L || ncol(mat_sig_new) == 0L) {
    warning("No valid peripheral signals remain after mat_sig filtering; returning empty results.", call. = FALSE)
    return(list(
      pairs_dact = empty_pairs,
      gene_pair = empty_pairs,
      brdn_sig_med_genes = character(),
      brdn_nonsig_med_genes = character(),
      meta = meta
    ))
  }

  pairs_raw <- .extract_pairs_from_sig(mat_sig_new, mat_p, mat_q)
  if (nrow(pairs_raw) == 0L) {
    warning("No significant pairs detected after filtering; returning empty results.", call. = FALSE)
    return(list(
      pairs_dact = empty_pairs,
      gene_pair = empty_pairs,
      brdn_sig_med_genes = character(),
      brdn_nonsig_med_genes = character(),
      meta = meta
    ))
  }

  pairs_raw$burden_pval <- p_burden_vec[match(pairs_raw$med_gene, names(p_burden_vec))]

  pairs_dact <- data.frame(
    rsid = as.character(pairs_raw$periph_cand),
    periph_cand = as.character(pairs_raw$periph_cand),
    med_gene = as.character(pairs_raw$med_gene),
    DANDELION_pval = as.numeric(pairs_raw$DANDELION_pval),
    burden_pval = as.numeric(pairs_raw$burden_pval),
    stringsAsFactors = FALSE
  )

  if (!is.null(mat_q)) pairs_dact$DANDELION_qvalue <- pairs_raw$DANDELION_qvalue

  key <- paste(pairs_dact$rsid, pairs_dact$med_gene, sep = "__")
  gene_pair <- pairs_dact[!duplicated(key), , drop = FALSE]

  groups <- .calculate_burden_groups(gene_pair, burden_threshold, p_col = "burden_pval")

  list(
    pairs_dact = pairs_dact,
    gene_pair = gene_pair,
    brdn_sig_med_genes = groups$sig,
    brdn_nonsig_med_genes = groups$nonsig,
    meta = meta
  )
}

 #' Summarize significant gene-to-mediator pairs
 #'
 #' Extract pair-level summaries from the GENE-mode output of `med_gene()`.
 #'
 #' @inheritParams calc_pair
 #'
 #' @return A list containing pair-level tables and summary metadata in GENE mode.
 #' @export
calc_pair_gene <- function(
    mat_sig = NULL,
    mat_p = NULL,
    p_burden = NULL,
    periph_candidates = NULL,
    burden_threshold = 1e-5,
    burden_gene_col = "gene_name",
    burden_p_col = "pval",
    show_progress = TRUE,
    verbose = TRUE,
    mat_q = NULL,
    ...
) {
  if (!is.null(mat_q)) .validate_mat_q(mat_q, mat_p)
  dots <- list(...)

  .abort_removed_aliases(dots, c(
    "mat.sig" = "'mat_sig'",
    "mat.p" = "'mat_p'",
    "p.burden" = "'p_burden'",
    "p.wes" = "'p_burden'",
    "p_wes" = "'p_burden'",
    "periph_cand" = "'periph_candidates'",
    "periph.list" = "'periph_candidates'",
    "gene1" = "'periph_candidates'",
    "gene1.list" = "'periph_candidates'",
    "candidate" = "'periph_candidates'",
    "burden_thres" = "'burden_threshold'",
    "p.burden.gene.col" = "'burden_gene_col'",
    "p.burden.p.col" = "'burden_p_col'",
    "show.progress" = "'show_progress'",
    "ref.table" = "'annotation_gene(gene_info = ...)'"
  ), call = sys.call())

  .warn_unused_dots(dots, "calc_pair_gene")

  if (is.null(mat_sig) || is.null(mat_p) || is.null(p_burden) || is.null(periph_candidates)) {
    stop("calc_pair_gene requires mat_sig, mat_p, p_burden, and periph_candidates.")
  }

  if (!is.matrix(mat_sig) || !is.matrix(mat_p)) {
    stop("mat_sig and mat_p must both be matrices.")
  }
  if (is.null(rownames(mat_sig)) || is.null(colnames(mat_sig))) {
    stop("mat_sig must include row and column names.")
  }
  if (is.null(rownames(mat_p)) || is.null(colnames(mat_p))) {
    stop("mat_p must include row and column names.")
  }

  if (!is.numeric(burden_threshold) || length(burden_threshold) != 1L || !is.finite(burden_threshold) ||
      burden_threshold <= 0 || burden_threshold >= 1) {
    stop("burden_threshold must be a single numeric value in (0,1).")
  }

  p_burden_vec <- .normalize_p_burden(
    p_burden = p_burden,
    gene_col = burden_gene_col,
    p_col = burden_p_col
  )

  periph_candidates <- unique(as.character(periph_candidates))
  periph_candidates <- periph_candidates[nzchar(periph_candidates)]
  n_periph_input <- length(periph_candidates)

  missing_periph <- setdiff(periph_candidates, colnames(mat_sig))
  if (length(missing_periph) > 0L) {
    msg <- sprintf(
      "%d peripheral candidates are missing in mat_sig columns. Example: %s",
      length(missing_periph),
      paste(utils::head(missing_periph, 5), collapse = ", ")
    )
    warning(msg, call. = FALSE)
    periph_candidates <- intersect(periph_candidates, colnames(mat_sig))
  }
  n_periph_kept <- length(periph_candidates)

  meta <- list(
    periph_mode = "GENE",
    calc_fn = "calc_pair_gene",
    burden_threshold = as.numeric(burden_threshold),
    burden_gene_col = as.character(burden_gene_col),
    burden_p_col = as.character(burden_p_col),
    n_periph_input = as.integer(n_periph_input),
    n_periph_kept = as.integer(n_periph_kept),
    timestamp = as.character(Sys.time())
  )

  empty_pairs <- data.frame(
    periph_cand = character(),
    med_gene = character(),
    DANDELION_pval = numeric(),
    burden_pval = numeric(),
    stringsAsFactors = FALSE
  )

  if (!is.null(mat_q)) empty_pairs$DANDELION_qvalue <- numeric()

  if (length(periph_candidates) == 0L) {
    stop("No overlapping periph_candidates with mat_sig columns after filtering.")
  }

  mat_sig_new <- mat_sig[, periph_candidates, drop = FALSE]
  row_keep <- rowSums(mat_sig_new != 0, na.rm = TRUE) != 0
  col_keep <- colSums(mat_sig_new != 0, na.rm = TRUE) != 0
  mat_sig_new <- mat_sig_new[row_keep, col_keep, drop = FALSE]

  if (nrow(mat_sig_new) == 0L || ncol(mat_sig_new) == 0L) {
    warning("No valid peripheral signals remain after mat_sig filtering; returning empty results.", call. = FALSE)
    return(list(
      pairs_dact = empty_pairs,
      gene_pair = empty_pairs,
      brdn_sig_med_genes = character(),
      brdn_nonsig_med_genes = character(),
      meta = meta
    ))
  }

  overlap_names <- intersect(rownames(mat_sig_new), colnames(mat_sig_new))
  if (length(overlap_names) > 0L) {
    idx <- cbind(match(overlap_names, rownames(mat_sig_new)), match(overlap_names, colnames(mat_sig_new)))
    mat_sig_new[idx] <- 0
  }

  row_keep <- rowSums(mat_sig_new != 0, na.rm = TRUE) != 0
  col_keep <- colSums(mat_sig_new != 0, na.rm = TRUE) != 0
  mat_sig_new <- mat_sig_new[row_keep, col_keep, drop = FALSE]

  if (nrow(mat_sig_new) == 0L || ncol(mat_sig_new) == 0L) {
    warning("No valid peripheral signals remain after self-overlap filtering; returning empty results.", call. = FALSE)
    return(list(
      pairs_dact = empty_pairs,
      gene_pair = empty_pairs,
      brdn_sig_med_genes = character(),
      brdn_nonsig_med_genes = character(),
      meta = meta
    ))
  }

  pairs_dact <- .extract_pairs_from_sig(mat_sig_new, mat_p, mat_q)
  pairs_dact$burden_pval <- p_burden_vec[match(pairs_dact$med_gene, names(p_burden_vec))]

  key <- paste(pairs_dact$periph_cand, pairs_dact$med_gene, sep = "__")
  gene_pair <- pairs_dact[!duplicated(key), , drop = FALSE]

  groups <- .calculate_burden_groups(gene_pair, burden_threshold, p_col = "burden_pval")

  list(
    pairs_dact = pairs_dact,
    gene_pair = gene_pair,
    brdn_sig_med_genes = groups$sig,
    brdn_nonsig_med_genes = groups$nonsig,
    meta = meta
  )
}

 #' Summarize significant distal-to-proximal pairs
 #'
 #' `calc_pair()` is the second step of the DANDELION workflow. It converts the
 #' output of `med_gene()` into pair-level summary tables for downstream
 #' annotation and chain analysis.
 #'
 #' @details
 #' `calc_pair()` dispatches to `calc_pair_snp()` or `calc_pair_gene()`
 #' according to `periph_mode`. It takes the binary significance matrix
 #' (`mat_sig`) and method-specific score matrix (`mat_p`) produced by `med_gene()`,
 #' combines them with burden association statistics from `p_burden`, and
 #' returns pair-level summaries.
 #'
 #' The function produces two related pair tables. `pairs_dact` contains the
 #' extracted significant distal-to-proximal pairs, while `gene_pair` is the
 #' corresponding non-redundant pair table used for downstream annotation and
 #' chain-level analysis.
 #'
 #' @param mat_q Optional full q-value matrix with the same dimensions and IDs
 #'   as mat_p. Adds DANDELION_qvalue to pair tables; NULL preserves legacy output.
 #' @param mat_sig A binary significance matrix returned by `med_gene()`,
 #'   indicating whether each distal-to-proximal pair passes the mediation
 #'   threshold.
 #' @param mat_p The `mat.p` matrix returned by `med_gene()`, aligned with
 #'   `mat_sig`. Values are copied to `DANDELION_pval`; for MDACT these are
 #'   uncalibrated joint scores. Supply `mat_q = med_result$mat.q` to retain
 #'   `DANDELION_qvalue` when summarizing MDACT results directly. Selection is
 #'   determined by `mat_sig`, not by applying a threshold to `mat_p`.
 #' @param p_burden A data frame or named numeric vector of p-values for
 #'   associations between candidate disease proximal genes (`med_gene`) and the
 #'   trait. If a data frame is supplied, `burden_gene_col` and `burden_p_col`
 #'   must be specified to identify the gene and p-value columns. If a named
 #'   numeric vector is supplied, no additional column specification is
 #'   required.
 #' @param periph_candidates A character vector of retained peripheral
 #'   candidates to summarize. These identifiers are typically taken from
 #'   `med_result$periph_candidate` after `med_gene()`.
 #' @param periph_mode Specifies the type of peripheral candidates. Set to
 #'   `"SNP"` when `periph_candidates` are variants, or `"GENE"` when they are
 #'   genes.
 #' @param burden_threshold The p-value threshold used to classify mediation
 #'   genes into burden-significant and burden-non-significant groups in the
 #'   returned summary.
 #' @param burden_gene_col The column name in `p_burden` that contains gene
 #'   identifiers, used only when `p_burden` is supplied as a data frame. These
 #'   identifiers should match the ID space used for `med_gene()`.
 #' @param burden_p_col The column name in `p_burden` that contains burden
 #'   association p-values, used only when `p_burden` is supplied as a data
 #'   frame.
 #' @param show_progress Logical; whether to display progress information during
 #'   pair summarization.
 #' @param verbose Logical; whether to print informative runtime messages.
 #' @param ... Additional arguments passed to the mode-specific implementation.
 #'
 #' @return A list with the following components:
 #' - `pairs_dact`: a data frame of significant distal-to-proximal pairs
 #'   extracted from `mat_sig` and `mat_p`.
 #' - `gene_pair`: a non-redundant pair table derived from `pairs_dact`, used
 #'   for downstream annotation and chain analysis.
 #' - `brdn_sig_med_genes`: a character vector of mediation genes with burden
 #'   p-values below `burden_threshold`.
 #' - `brdn_nonsig_med_genes`: a character vector of mediation genes with burden
 #'   p-values above `burden_threshold`.
 #' - `meta`: a list of metadata describing the summarization step, including
 #'   `periph_mode` and burden settings.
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
 #' }
#' @export
calc_pair <- function(
    mat_sig = NULL,
    mat_p = NULL,
    p_burden = NULL,
    periph_candidates = NULL,
    periph_mode = NULL,
    burden_threshold = 1e-5,
    burden_gene_col = "gene_name",
    burden_p_col = "pval",
    show_progress = TRUE,
    verbose = TRUE,
    mat_q = NULL,
    ...
) {
  if (!is.null(mat_q)) .validate_mat_q(mat_q, mat_p)
  dots <- list(...)

  .abort_removed_aliases(dots, c(
    "periph.type" = "'periph_mode'",
    "gene1.type" = "'periph_mode'",
    "mat.sig" = "'mat_sig'",
    "mat.p" = "'mat_p'"
  ), call = sys.call())

  periph_mode <- .normalize_periph_mode(periph_mode, arg_name = "periph_mode")

  res <- if (periph_mode == "SNP") {
    do.call(calc_pair_snp, c(list(
      mat_sig = mat_sig,
      mat_p = mat_p,
      mat_q = mat_q,
      p_burden = p_burden,
      periph_candidates = periph_candidates,
      burden_threshold = burden_threshold,
      burden_gene_col = burden_gene_col,
      burden_p_col = burden_p_col,
      show_progress = show_progress,
      verbose = verbose
    ), dots))
  } else {
    do.call(calc_pair_gene, c(list(
      mat_sig = mat_sig,
      mat_p = mat_p,
      mat_q = mat_q,
      p_burden = p_burden,
      periph_candidates = periph_candidates,
      burden_threshold = burden_threshold,
      burden_gene_col = burden_gene_col,
      burden_p_col = burden_p_col,
      show_progress = show_progress,
      verbose = verbose
    ), dots))
  }

  if (!is.list(res)) return(res)
  if (is.null(res$meta) || !is.list(res$meta)) {
    res$meta <- list()
  }
  res$meta$periph_mode <- periph_mode
  if (is.null(res$meta$calc_fn)) {
    res$meta$calc_fn <- if (periph_mode == "SNP") "calc_pair_snp" else "calc_pair_gene"
  }
  res
}
