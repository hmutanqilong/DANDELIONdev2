test_that('annotation_gene handles empty pair tables', {
  empty_calc <- list(
    pairs_dact = data.frame(
      periph_cand = character(),
      med_gene = character(),
      DANDELION_pval = numeric(),
      burden_pval = numeric(),
      stringsAsFactors = FALSE
    ),
    meta = list(periph_mode = 'GENE')
  )

  out <- annotation_gene(
    calc_result = empty_calc,
    gene_info = gene_position_hg19,
    gene_id_col = 'gene_name',
    show_progress = FALSE,
    verbose = FALSE
  )

  expect_s3_class(out$pairs_annotated, 'data.frame')
  expect_s3_class(out$gene_pair_annotated, 'data.frame')
  expect_equal(nrow(out$pairs_annotated), 0)
  expect_equal(nrow(out$gene_pair_annotated), 0)
})

test_that('annotation_snp handles empty pair tables', {
  empty_calc <- list(
    pairs_dact = data.frame(
      periph_cand = character(),
      med_gene = character(),
      DANDELION_pval = numeric(),
      burden_pval = numeric(),
      rsid = character(),
      stringsAsFactors = FALSE
    ),
    meta = list(periph_mode = 'SNP')
  )

  out <- annotation_snp(
    calc_result = empty_calc,
    cis_gene_anno = data.frame(
      SNP = character(),
      GeneSymbol = character(),
      stringsAsFactors = FALSE
    ),
    snp_info = data.frame(
      SNP = character(),
      SNPChr = character(),
      SNPPos = integer(),
      stringsAsFactors = FALSE
    ),
    gene_info = gene_position_hg19,
    gene_id_col = 'gene_name',
    show_progress = FALSE,
    verbose = FALSE
  )

  expect_s3_class(out$pairs_annotated, 'data.frame')
  expect_s3_class(out$gene_pair_annotated, 'data.frame')
  expect_equal(nrow(out$pairs_annotated), 0)
  expect_equal(nrow(out$gene_pair_annotated), 0)
  expect_length(out$unresolved_rsid, 0)
})
