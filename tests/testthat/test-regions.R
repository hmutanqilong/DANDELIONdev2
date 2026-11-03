test_that("nearby long genes merge without changing dev labels or pair fields", {
  ref <- data.frame(gene_name = c("B", "A"), Chromosome = "chr1",
    start = c(1.9e6, 1e6), end = c(2.5e6, 1.6e6))
  pairs <- data.frame(periph_anno = c("B", "A", "B"), med_gene = c("X", "Y", "Z"),
    DANDELION_pval = c(.01, .02, .03), DANDELION_qvalue = c(.02, .04, .05))
  out <- .collapse_gene_regions(pairs, ref, "gene_name", show_progress = FALSE)
  expect_identical(out$region, rep("A|B", 3))
  expect_identical(out[names(pairs)], pairs)
})

test_that("region merging includes the boundary and extends along a chain", {
  ref <- data.frame(gene_name = c("Z", "A", "M", "D"), Chromosome = "chr1",
    start = c(1e6, 1.6e6, 2.2e6, 2.800001e6),
    end = c(1.1e6, 1.7e6, 2.3e6, 2.9e6))
  pairs <- data.frame(periph_anno = ref$gene_name)
  out <- .collapse_gene_regions(pairs, ref, "gene_name", show_progress = FALSE)
  expect_identical(out$region, c(rep("A|M|Z", 3), "D"))
  narrow <- .collapse_gene_regions(pairs, ref, "gene_name", show_progress = FALSE, window = 4e5)
  expect_identical(narrow$region, ref$gene_name)
  shuffled <- .collapse_gene_regions(pairs, ref[c(4, 2, 1, 3), ], "gene_name", show_progress = FALSE)
  expect_identical(shuffled, out)
})

test_that("nested genes keep the furthest region end and chromosomes stay separate", {
  ref <- data.frame(gene_name = c("A", "B", "C", "D"),
    Chromosome = c("chr1", "chr1", "chr1", "chr2"),
    start = c(1e6, 1.2e6, 2.4e6, 1e6), end = c(2e6, 1.3e6, 2.5e6, 2e6))
  pairs <- data.frame(periph_anno = c("A", "B", "C", "D", "unmapped"))
  out <- .collapse_gene_regions(pairs, ref, "gene_name", show_progress = FALSE)
  expect_identical(out$region, c(rep("A|B|C", 3), "D", "unmapped"))
})
