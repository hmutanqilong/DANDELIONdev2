testthat::skip_if_not_installed("HDMT", minimum_version = "1.0.5")
test_that("threshold updates use all stored q-values and do not refit MDACT", {
  args <- mdact_args()
  fit <- suppressWarnings(do.call(dandelion, c(args, list(method="MDACT"))))
  original <- serialize(fit, NULL)
  changed <- update_fdr(fit, 0.05, show_progress=FALSE, verbose=FALSE)
  args$target_fdr <- 0.05
  direct <- suppressWarnings(do.call(dandelion, c(args, list(method="MDACT"))))
  expect_equal(changed$med_result, direct$med_result)
  expect_equal(changed$calc_pair$pairs_dact, direct$calc_pair$pairs_dact)
  expect_identical(serialize(fit,NULL), original)
  expect_identical(changed$med_gene, changed$med_result)
  expect_identical(changed$calc_pair, changed$calc_result)
  restored <- update_fdr(changed, 0.1, show_progress=FALSE, verbose=FALSE)
  expect_equal(restored$calc_pair$pairs_dact, fit$calc_pair$pairs_dact)
  path <- tempfile(fileext=".rds"); saveRDS(fit,path)
  expect_equal(update_fdr(readRDS(path),.05,show_progress=FALSE,verbose=FALSE)$med_result, changed$med_result)
  expect_error(update_fdr(fit, 1), "target_fdr")
  expect_error(update_fdr(fit$calc_pair$gene_pair, .05), "complete")
})

test_that("legacy DACT threshold update preserves schema and requires burden", {
  args <- mdact_args()
  fit <- suppressWarnings(do.call(dandelion,args))
  expect_error(update_fdr(fit,.05), "p_burden")
  updated <- suppressWarnings(update_fdr(fit,.05,p_burden=args$p_burden,
    show_progress=FALSE,verbose=FALSE))
  args$target_fdr <- .05
  direct <- suppressWarnings(do.call(dandelion,args))
  expect_equal(updated$med_result,direct$med_result)
  expect_equal(updated$calc_pair$pairs_dact,direct$calc_pair$pairs_dact)
  expect_named(updated,names(fit))
  expect_false("DANDELION_qvalue" %in% names(updated$calc_pair$pairs_dact))
})
test_that("threshold relaxation recovers previously excluded pairs using stored q", {
  args <- mdact_args()
  fit <- suppressWarnings(do.call(dandelion, c(args,list(method="MDACT"))))
  q <- fit$med_result$mat.q
  q[is.finite(q)] <- 0.8
  q[1:3,1] <- c(.03,.07,.15)
  fit$med_result$mat.q <- q
  fit$med_gene <- fit$med_result
  low <- update_fdr(fit,.05,show_progress=FALSE,verbose=FALSE)
  middle <- update_fdr(low,.1,show_progress=FALSE,verbose=FALSE)
  high <- update_fdr(middle,.2,show_progress=FALSE,verbose=FALSE)
  expect_equal(nrow(low$calc_pair$pairs_dact),1)
  expect_equal(nrow(middle$calc_pair$pairs_dact),2)
  expect_equal(nrow(high$calc_pair$pairs_dact),3)
  expect_equal(high$calc_pair$pairs_dact$DANDELION_qvalue,c(.03,.07,.15))
  expect_identical(high$med_result$mat.q,q)
})
