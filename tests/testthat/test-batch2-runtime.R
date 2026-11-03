test_that("emit_info uses stdout and not messages", {
  expect_output(
    DANDELIONdev2:::.emit_info("hello", verbose = TRUE),
    "\\[INFO\\] hello"
  )
  expect_silent(
    DANDELIONdev2:::.emit_info("hidden", verbose = FALSE)
  )
})

test_that("validate_p_trans reports NA-only invalidity as INFO with percentage", {
  p_trans <- matrix(c(0.1, NA, 0.2, NaN), nrow = 2, byrow = TRUE)
  rownames(p_trans) <- c("g1", "g2")
  colnames(p_trans) <- c("s1", "s2")

  expect_output(
    out <- DANDELIONdev2:::.validate_p_trans(p_trans),
    "\\[INFO\\].*50(\\.0+)?%.*NA/NaN"
  )
  expect_true(is.matrix(out))
  expect_true(all(is.na(out[, 2])))
})

test_that("validate_p_trans keeps warning for Inf and outside-range values", {
  p_trans <- matrix(c(0.1, Inf, 1.2, 0.2), nrow = 2, byrow = TRUE)
  rownames(p_trans) <- c("g1", "g2")
  colnames(p_trans) <- c("s1", "s2")

  expect_warning(
    DANDELIONdev2:::.validate_p_trans(p_trans),
    "Inf/-Inf = 1, outside \\[0,1\\] = 1"
  )
})

test_that("med_gene emits Preflight passed when there is no extra preflight info", {
  p_trans_df <- as.data.frame(toy_gene_example$p_trans[1:20, 1:5, drop = FALSE])
  burden_df <- toy_gene_example$p_burden[toy_gene_example$p_burden$gene_name %in% rownames(p_trans_df), , drop = FALSE]
  gene_ids <- unique(c(rownames(p_trans_df), colnames(p_trans_df)))
  gene_info_df <- gene_position_hg19[gene_position_hg19$gene_name %in% gene_ids, , drop = FALSE]

  expect_output(
    med_gene(
      p_trans = p_trans_df,
      p_burden = burden_df,
      gene_info = gene_info_df,
      gene_id_col = "gene_name",
      periph_candidates = colnames(p_trans_df)[1:2],
      periph_mode = "GENE",
      target_fdr = 0.2,
      dist = 5e6,
      n_cores = 1,
      show_progress = FALSE,
      burden_p_col = "p_value",
      verbose = TRUE
    ),
    "\\[INFO\\] Preflight passed\\."
  )
})

test_that("med_gene emits scanning before detected summary", {
  p_trans_df <- as.data.frame(toy_gene_example$p_trans[1:20, 1:5, drop = FALSE])
  burden_df <- toy_gene_example$p_burden[toy_gene_example$p_burden$gene_name %in% rownames(p_trans_df), , drop = FALSE]
  gene_ids <- unique(c(rownames(p_trans_df), colnames(p_trans_df)))
  gene_info_df <- gene_position_hg19[gene_position_hg19$gene_name %in% gene_ids, , drop = FALSE]

  txt <- capture.output(
    med_gene(
      p_trans = p_trans_df,
      p_burden = burden_df,
      gene_info = gene_info_df,
      gene_id_col = "gene_name",
      periph_candidates = c(colnames(p_trans_df)[1:2], "NOT_A_GENE"),
      periph_mode = "GENE",
      target_fdr = 0.2,
      dist = 5e6,
      n_cores = 1,
      show_progress = FALSE,
      burden_p_col = "p_value",
      verbose = TRUE
    )
  )

  scan_idx <- grep("\\[INFO\\] Scanning", txt)
  detect_idx <- grep("\\[INFO\\] Detected peripheral gene candidates", txt)
  expect_true(length(scan_idx) == 1L)
  expect_true(length(detect_idx) == 1L)
  expect_true(scan_idx < detect_idx)
})

test_that("dandelion returns empty calc_result instead of failing on empty med_gene output", {
  p_trans <- matrix(NA_real_, nrow = 4, ncol = 2)
  rownames(p_trans) <- c("g1", "g2", "g3", "g4")
  colnames(p_trans) <- c("rs1", "rs2")
  p_burden <- data.frame(
    gene_name = c("g1", "g2", "g3", "g4"),
    p_value = c(0.1, 0.2, 0.3, 0.4),
    stringsAsFactors = FALSE
  )
  gene_info <- data.frame(
    Chromosome = c("chr1", "chr1", "chr1", "chr1"),
    start = c(1L, 10L, 20L, 30L),
    end = c(5L, 15L, 25L, 35L),
    gene_name = c("g1", "g2", "g3", "g4"),
    type = c("protein_coding", "protein_coding", "protein_coding", "protein_coding"),
    strand = c("+", "+", "+", "+"),
    stringsAsFactors = FALSE
  )
  snp_info <- data.frame(
    SNP = c("rs1", "rs2"),
    SNPChr = c("chr1", "chr1"),
    SNPPos = c(100L, 200L),
    stringsAsFactors = FALSE
  )

  expect_output(
    res <- dandelion(
      p_trans = p_trans,
      p_burden = p_burden,
      gene_info = gene_info,
      gene_id_col = "gene_name",
      periph_candidates = colnames(p_trans),
      periph_mode = "SNP",
      target_fdr = 0.1,
      dist = 5e6,
      snp_info = snp_info,
      burden_threshold = 0.05,
      n_cores = 1,
      show_progress = FALSE,
      burden_p_col = "p_value",
      verbose = TRUE
    ),
    "Skipping calc_pair because med_gene detected no peripheral candidates"
  )

  expect_true(is.list(res))
  expect_true(all(c("med_result", "calc_result") %in% names(res)))
  expect_identical(res$med_result$periph_candidate, character(0))
  expect_true(is.list(res$calc_result))
  expect_equal(nrow(res$calc_result$pairs_dact), 0)
  expect_equal(nrow(res$calc_result$gene_pair), 0)
  expect_identical(res$calc_result$meta$empty_reason, "no_peripheral_candidates_detected")
})

test_that("annotation and find_gene_chain accept empty calc_result from dandelion", {
  empty_calc <- list(
    pairs_dact = data.frame(
      rsid = character(),
      periph_cand = character(),
      med_gene = character(),
      DANDELION_pval = numeric(),
      burden_pval = numeric(),
      stringsAsFactors = FALSE
    ),
    gene_pair = data.frame(
      rsid = character(),
      periph_cand = character(),
      med_gene = character(),
      DANDELION_pval = numeric(),
      burden_pval = numeric(),
      stringsAsFactors = FALSE
    ),
    brdn_sig_med_genes = character(),
    brdn_nonsig_med_genes = character(),
    meta = list(
      periph_mode = "SNP",
      empty_reason = "no_peripheral_candidates_detected"
    )
  )

  anno <- annotation(
    calc_result = empty_calc,
    snp_info = toy_snp_example$snp_info_hg19,
    gene_info = gene_position_hg19,
    gene_id_col = "gene_name",
    show_progress = FALSE,
    verbose = FALSE
  )

  chains <- find_gene_chain(
    annotation_result = anno,
    table = "pairs_annotated",
    verbose = FALSE
  )

  expect_equal(nrow(anno$pairs_annotated), 0)
  expect_equal(nrow(anno$gene_pair_annotated), 0)
  expect_equal(nrow(chains$chain_summary), 0)
  expect_equal(nrow(chains$chain_edges), 0)
  expect_equal(nrow(chains$edge_table), 0)
})

test_that("annotation unwraps dandelion output via calc_result", {
  fit <- list(
    med_result = list(periph_candidate = character()),
    calc_result = list(
      pairs_dact = data.frame(
        rsid = character(),
        periph_cand = character(),
        med_gene = character(),
        DANDELION_pval = numeric(),
        burden_pval = numeric(),
        stringsAsFactors = FALSE
      ),
      gene_pair = data.frame(
        rsid = character(),
        periph_cand = character(),
        med_gene = character(),
        DANDELION_pval = numeric(),
        burden_pval = numeric(),
        stringsAsFactors = FALSE
      ),
      brdn_sig_med_genes = character(),
      brdn_nonsig_med_genes = character(),
      meta = list(
        periph_mode = "SNP",
        empty_reason = "no_peripheral_candidates_detected"
      )
    )
  )

  anno <- annotation(
    calc_result = fit,
    snp_info = toy_snp_example$snp_info_hg19,
    gene_info = gene_position_hg19,
    gene_id_col = "gene_name",
    show_progress = FALSE,
    verbose = FALSE
  )

  expect_equal(nrow(anno$pairs_annotated), 0)
  expect_equal(nrow(anno$gene_pair_annotated), 0)
})
