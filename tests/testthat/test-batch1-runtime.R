test_that("annotation_snp falls back to nearest-TSS when cis_gene_anno is NULL", {
  rsid <- toy_snp_example$snp_info_hg19$SNP[1]
  calc_result <- list(
    pairs_dact = data.frame(
      periph_cand = rsid,
      med_gene = rownames(toy_snp_example$p_trans)[1],
      DANDELION_pval = 0.01,
      burden_pval = 0.02,
      rsid = rsid,
      stringsAsFactors = FALSE
    ),
    meta = list(periph_mode = "SNP")
  )

  expect_output(
    out <- annotation_snp(
      calc_result = calc_result,
      cis_gene_anno = NULL,
      snp_info = toy_snp_example$snp_info_hg19,
      gene_info = gene_position_hg19,
      gene_id_col = "gene_name",
      show_progress = FALSE,
      verbose = TRUE
    ),
    "\\[INFO\\].*nearest-TSS fallback"
  )

  expect_equal(nrow(out$pairs_annotated), 1)
  expect_true(out$pairs_annotated$anno_type[1] %in% c("nearest_tss", "unresolved"))
})

test_that("validate_p_trans accepts numeric data.frame input", {
  p_trans_df <- as.data.frame(toy_gene_example$p_trans[1:5, 1:3, drop = FALSE])
  out <- DANDELIONdev2:::.validate_p_trans(p_trans_df)

  expect_true(is.matrix(out))
  expect_true(is.numeric(out))
  expect_identical(dim(out), c(5L, 3L))
  expect_identical(rownames(out), rownames(toy_gene_example$p_trans)[1:5])
  expect_identical(colnames(out), colnames(toy_gene_example$p_trans)[1:3])
})

test_that("validate_p_trans rejects character-containing input", {
  p_trans_bad <- as.data.frame(toy_gene_example$p_trans[1:5, 1:3, drop = FALSE])
  p_trans_bad[[1]] <- as.character(p_trans_bad[[1]])

  expect_error(
    DANDELIONdev2:::.validate_p_trans(p_trans_bad),
    "character or factor columns"
  )
})

test_that("med_gene emits INFO message for dropped peripheral candidates", {
  p_trans_df <- as.data.frame(toy_gene_example$p_trans[1:20, 1:5, drop = FALSE])
  burden_df <- toy_gene_example$p_burden[toy_gene_example$p_burden$gene_name %in% rownames(p_trans_df), , drop = FALSE]
  gene_ids <- unique(c(rownames(p_trans_df), colnames(p_trans_df)))
  gene_info_df <- gene_position_hg19[gene_position_hg19$gene_name %in% gene_ids, , drop = FALSE]

  expect_output(
    out <- med_gene(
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
    ),
    "\\[INFO\\].*periph_candidates has 1 entries not found in p_trans columns"
  )

  expect_true(is.list(out))
  expect_true(all(c("periph_candidate", "mat.sig", "mat.p") %in% names(out)))
})

test_that("annotation_gene uses original_id when no symbol conversion is applied", {
  calc_result <- list(
    pairs_dact = data.frame(
      periph_cand = "OR2W3",
      med_gene = "JAM3",
      DANDELION_pval = 0.01,
      burden_pval = 0.02,
      stringsAsFactors = FALSE
    ),
    meta = list(periph_mode = "GENE")
  )

  out <- annotation_gene(
    calc_result = calc_result,
    gene_info = gene_position_hg19,
    gene_id_col = "gene_name",
    show_progress = FALSE,
    verbose = FALSE
  )

  expect_identical(out$pairs_annotated$anno_type, "original_id")
})
