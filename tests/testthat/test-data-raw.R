test_that("data-raw common helpers can be sourced and strip Ensembl versions", {
  candidates <- c(
    file.path(test_path("..", ".."), "data-raw", "build_gene_position_common.R"),
    file.path(test_path("..", "..", ".."), "data-raw", "build_gene_position_common.R"),
    file.path("data-raw", "build_gene_position_common.R")
  )
  helper_path <- candidates[file.exists(candidates)][1]
  if (is.na(helper_path) || !nzchar(helper_path)) {
    skip("data-raw scripts are not available in the current test context.")
  }
  helper_path <- normalizePath(helper_path, mustWork = TRUE)
  e <- new.env(parent = baseenv())
  source(helper_path, local = e)

  expect_true(exists("strip_ensembl_version", envir = e, inherits = FALSE))
  expect_equal(
    e$strip_ensembl_version(c("ENSG000001.12", "ENSG000002", "ENSG000003.7_10", "ENSG000004_9")),
    c("ENSG000001", "ENSG000002", "ENSG000003", "ENSG000004")
  )
})
