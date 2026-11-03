test_that("public API functions exist", {
  expected <- c(
    "med_gene",
    "calc_pair",
    "calc_pair_snp",
    "calc_pair_gene",
    "annotation",
    "annotation_snp",
    "annotation_gene",
    "find_gene_chain",
    "dandelion"
  )

  missing <- expected[!vapply(expected, exists, logical(1), mode = "function", inherits = TRUE)]
  expect_length(missing, 0)
})

test_that("public datasets exist", {
  expect_true(exists("toy_snp_example", inherits = TRUE))
  expect_true(exists("toy_gene_example", inherits = TRUE))
  expect_true(exists("gene_position_hg19", inherits = TRUE))
  expect_true(exists("gene_position_hg38", inherits = TRUE))
})

test_that("gene position datasets have the expected structure", {
  expect_s3_class(gene_position_hg19, "data.frame")
  expect_s3_class(gene_position_hg38, "data.frame")

  required_cols <- c("Chromosome", "start", "end", "gene_ID", "gene_name", "type", "strand")

  expect_true(all(required_cols %in% colnames(gene_position_hg19)))
  expect_true(all(required_cols %in% colnames(gene_position_hg38)))
  expect_true(all(grepl("^chr", gene_position_hg19$Chromosome)))
  expect_true(all(grepl("^chr", gene_position_hg38$Chromosome)))
  expect_true(is.integer(gene_position_hg19$start))
  expect_true(is.integer(gene_position_hg19$end))
  expect_true(is.integer(gene_position_hg38$start))
  expect_true(is.integer(gene_position_hg38$end))
  expect_identical(anyDuplicated(gene_position_hg19$gene_ID), 0L)
  expect_identical(anyDuplicated(gene_position_hg38$gene_ID), 0L)
})

test_that("toy datasets have the expected minimal structure", {
  expect_true(is.matrix(toy_snp_example$p_trans))
  expect_true(is.matrix(toy_gene_example$p_trans))
  expect_true(is.data.frame(toy_snp_example$p_burden))
  expect_true(is.data.frame(toy_gene_example$p_burden))
  expect_equal(names(toy_snp_example$p_burden), c("gene_name", "p_value"))
  expect_equal(names(toy_gene_example$p_burden), c("gene_name", "p_value"))
  expect_equal(names(toy_snp_example$snp_info_hg19), c("SNP", "SNPChr", "SNPPos"))
  expect_true(is.integer(toy_snp_example$snp_info_hg19$SNPPos))
})
