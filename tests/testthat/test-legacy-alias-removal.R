local_toy_gene_inputs <- function() {
  p_trans <- toy_gene_example$p_trans[1:20, 1:5, drop = FALSE]
  p_burden <- toy_gene_example$p_burden[
    toy_gene_example$p_burden$gene_name %in% rownames(p_trans),
    , drop = FALSE
  ]
  gene_ids <- unique(c(rownames(p_trans), colnames(p_trans)))
  gene_info <- gene_position_hg19[gene_position_hg19$gene_name %in% gene_ids, , drop = FALSE]
  list(
    p_trans = p_trans,
    p_burden = p_burden,
    gene_info = gene_info,
    periph_candidates = colnames(p_trans)[1:2]
  )
}

local_toy_snp_inputs <- function() {
  list(
    p_trans = toy_snp_example$p_trans[, 1:5, drop = FALSE],
    p_burden = toy_snp_example$p_burden,
    gene_info = gene_position_hg19,
    periph_candidates = colnames(toy_snp_example$p_trans)[1:2],
    snp_info = toy_snp_example$snp_info_hg19,
    cis_gene_anno = toy_snp_example$cis_gene_anno
  )
}

local_error_message <- function(expr) {
  err <- tryCatch(
    {
      force(expr)
      NULL
    },
    error = function(e) e
  )
  if (is.null(err)) return(NULL)
  conditionMessage(err)
}

test_that("med_gene rejects removed legacy aliases with migration guidance", {
  x <- local_toy_gene_inputs()

  expect_identical(local_error_message(
    med_gene(
      p.trans = x$p_trans,
      p_burden = x$p_burden,
      gene_info = x$gene_info,
      gene_id_col = "gene_name",
      periph_candidates = x$periph_candidates,
      periph_mode = "GENE",
      burden_p_col = "p_value",
      show_progress = FALSE,
      verbose = FALSE
    )),
    "Argument 'p.trans' has been removed; use 'p_trans' instead."
  )

  expect_identical(local_error_message(
    med_gene(
      p_trans = x$p_trans,
      p_burden = x$p_burden,
      ref_table = x$gene_info,
      gene_id_col = "gene_name",
      periph_candidates = x$periph_candidates,
      periph_mode = "GENE",
      burden_p_col = "p_value",
      show_progress = FALSE,
      verbose = FALSE
    )),
    "Argument 'ref_table' has been removed; use 'gene_info' instead."
  )

  expect_identical(local_error_message(
    med_gene(
      p_trans = x$p_trans,
      p_burden = x$p_burden,
      gene_info = x$gene_info,
      ref_id_col = "gene_name",
      periph_candidates = x$periph_candidates,
      periph_mode = "GENE",
      burden_p_col = "p_value",
      show_progress = FALSE,
      verbose = FALSE
    )),
    "Argument 'ref_id_col' has been removed; use 'gene_id_col' instead."
  )

  expect_identical(local_error_message(
    med_gene(
      p_trans = x$p_trans,
      p_burden = x$p_burden,
      gene_info = x$gene_info,
      gene_id_col = "gene_name",
      periph_candidates = x$periph_candidates,
      gene1.type = "GENE",
      burden_p_col = "p_value",
      show_progress = FALSE,
      verbose = FALSE
    )),
    "Argument 'gene1.type' has been removed; use 'periph_mode' instead."
  )

  expect_identical(local_error_message(
    med_gene(
      p_trans = x$p_trans,
      p_burden = x$p_burden,
      gene_info = x$gene_info,
      gene_id_col = "gene_name",
      periph_candidates = x$periph_candidates,
      periph_mode = "GENE",
      burden_p_col = "p_value",
      n.cores = 1,
      show_progress = FALSE,
      verbose = FALSE
    )),
    "Argument 'n.cores' has been removed; use 'n_cores' instead."
  )
})

test_that("downstream APIs reject removed legacy aliases with migration guidance", {
  x <- local_toy_gene_inputs()
  med <- med_gene(
    p_trans = x$p_trans,
    p_burden = x$p_burden,
    gene_info = x$gene_info,
    gene_id_col = "gene_name",
    periph_candidates = x$periph_candidates,
    periph_mode = "GENE",
    target_fdr = 0.2,
    burden_p_col = "p_value",
    n_cores = 1,
    show_progress = FALSE,
    verbose = FALSE
  )

  expect_identical(local_error_message(
    calc_pair_gene(
      mat.sig = med$mat.sig,
      mat_p = med$mat.p,
      p_burden = x$p_burden,
      periph_candidates = med$periph_candidate,
      burden_p_col = "p_value",
      show_progress = FALSE,
      verbose = FALSE
    )),
    "Argument 'mat.sig' has been removed; use 'mat_sig' instead."
  )

  expect_identical(local_error_message(
    calc_pair_gene(
      mat_sig = med$mat.sig,
      mat.p = med$mat.p,
      p_burden = x$p_burden,
      periph_candidates = med$periph_candidate,
      burden_p_col = "p_value",
      show_progress = FALSE,
      verbose = FALSE
    )),
    "Argument 'mat.p' has been removed; use 'mat_p' instead."
  )

  expect_identical(local_error_message(
    calc_pair_gene(
      mat_sig = med$mat.sig,
      mat_p = med$mat.p,
      p_burden = x$p_burden,
      periph_cand = med$periph_candidate,
      burden_p_col = "p_value",
      show_progress = FALSE,
      verbose = FALSE
    )),
    "Argument 'periph_cand' has been removed; use 'periph_candidates' instead."
  )
})

test_that("annotation APIs reject removed legacy aliases with migration guidance", {
  s <- local_toy_snp_inputs()

  calc_snp <- list(
    pairs_dact = data.frame(
      rsid = s$snp_info$SNP[1],
      periph_cand = s$snp_info$SNP[1],
      med_gene = rownames(s$p_trans)[1],
      DANDELION_pval = 0.01,
      burden_pval = 0.02,
      stringsAsFactors = FALSE
    ),
    gene_pair = data.frame(
      rsid = s$snp_info$SNP[1],
      periph_cand = s$snp_info$SNP[1],
      med_gene = rownames(s$p_trans)[1],
      DANDELION_pval = 0.01,
      burden_pval = 0.02,
      stringsAsFactors = FALSE
    ),
    brdn_sig_med_genes = character(),
    brdn_nonsig_med_genes = character(),
    meta = list(periph_mode = "SNP")
  )

  expect_identical(local_error_message(
    annotation_snp(
      result.pair = calc_snp,
      snp_info = s$snp_info,
      gene_info = gene_position_hg19,
      gene_id_col = "gene_name",
      show_progress = FALSE,
      verbose = FALSE
    )),
    "Argument 'result.pair' has been removed; use 'calc_result' instead."
  )

  expect_identical(local_error_message(
    annotation_snp(
      calc_result = calc_snp,
      snp_ref = s$snp_info,
      gene_info = gene_position_hg19,
      gene_id_col = "gene_name",
      show_progress = FALSE,
      verbose = FALSE
    )),
    "Argument 'snp_ref' has been removed; use 'snp_info' instead."
  )

  calc_gene <- list(
    pairs_dact = data.frame(
      periph_cand = colnames(x <- local_toy_gene_inputs()$p_trans)[1],
      med_gene = rownames(local_toy_gene_inputs()$p_trans)[1],
      DANDELION_pval = 0.01,
      burden_pval = 0.02,
      stringsAsFactors = FALSE
    ),
    gene_pair = data.frame(
      periph_cand = colnames(local_toy_gene_inputs()$p_trans)[1],
      med_gene = rownames(local_toy_gene_inputs()$p_trans)[1],
      DANDELION_pval = 0.01,
      burden_pval = 0.02,
      stringsAsFactors = FALSE
    ),
    brdn_sig_med_genes = character(),
    brdn_nonsig_med_genes = character(),
    meta = list(periph_mode = "GENE")
  )

  expect_identical(local_error_message(
    annotation_gene(
      result.pair = calc_gene,
      gene_info = gene_position_hg19,
      gene_id_col = "gene_name",
      show_progress = FALSE,
      verbose = FALSE
    )),
    "Argument 'result.pair' has been removed; use 'calc_result' instead."
  )

  expect_identical(local_error_message(
    annotation_gene(
      calc_result = calc_gene,
      gene_info = gene_position_hg19,
      gene_id_col = "gene_name",
      gene_symbol_col = "gene_name",
      show_progress = FALSE,
      verbose = FALSE
    )),
    "Argument 'gene_symbol_col' has been removed; use 'symbol_col' instead."
  )
})

test_that("dandelion rejects removed legacy aliases with migration guidance", {
  s <- local_toy_snp_inputs()

  expect_identical(local_error_message(
    dandelion(
      p.trans = s$p_trans,
      p_burden = s$p_burden,
      gene_info = s$gene_info,
      gene_id_col = "gene_name",
      periph_candidates = s$periph_candidates,
      periph_mode = "SNP",
      snp_info = s$snp_info,
      burden_p_col = "p_value",
      n_cores = 1,
      show_progress = FALSE,
      verbose = FALSE
    )),
    "Argument 'p.trans' has been removed; use 'p_trans' instead."
  )

  expect_identical(local_error_message(
    dandelion(
      p_trans = s$p_trans,
      p_burden = s$p_burden,
      gene_info = s$gene_info,
      gene_id_col = "gene_name",
      gene1.list = s$periph_candidates,
      periph_mode = "SNP",
      snp_info = s$snp_info,
      burden_p_col = "p_value",
      n_cores = 1,
      show.progress = FALSE,
      verbose = FALSE
    )),
    "Argument 'gene1.list' has been removed; use 'periph_candidates' instead."
  )
})
