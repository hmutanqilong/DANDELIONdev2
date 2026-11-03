testthat::skip_if_not_installed("HDMT", minimum_version = "1.0.5")
test_that("MDACT is explicit and default DACT schema remains unchanged", {
  expect_true("method" %in% names(formals(dandelion)))
  args <- mdact_args()
  legacy <- suppressWarnings(do.call(dandelion, args))
  explicit <- suppressWarnings(do.call(dandelion, c(args, list(method = "DACT"))))
  expect_equal(legacy$med_result, explicit$med_result)
  expect_named(legacy$med_result, c("periph_candidate", "mat.sig", "mat.p"))
  expect_false("DANDELION_qvalue" %in% names(legacy$calc_pair$pairs_dact))
  expect_error(do.call(dandelion, c(args, list(method = "BH"))), "arg|method")
})

test_that("MDACT preserves score, calibrated P and q through both annotation modes", {
  for (mode in c("GENE", "SNP")) {
    args <- mdact_args(mode)
    fit <- suppressWarnings(do.call(dandelion, c(args, list(method = "MDACT"))))
    med <- fit$med_result
    expect_identical(med$method, "MDACT")
    expect_equal(dimnames(med$mat.q), dimnames(med$mat.p))
    expect_equal(is.na(med$mat.q), is.na(med$mat.p))
    for (j in seq_len(ncol(med$mat.q))) {
      ok <- is.finite(med$mat.p_calibrated[, j])
      expected <- try(qvalue::qvalue(med$mat.p_calibrated[ok, j], lfdr.out = FALSE)$qvalues, silent = TRUE)
      if (inherits(expected, "try-error")) expected <- qvalue::qvalue(med$mat.p_calibrated[ok, j], pi0 = 1, lfdr.out = FALSE)$qvalues
      expect_equal(unname(med$mat.q[ok, j]), unname(expected))
    }
    anno <- if (mode == "GENE") annotation_gene(fit$calc_pair, gene_info = args$gene_info,
      gene_id_col = "gene_name", show_progress = FALSE, verbose = FALSE) else
      annotation_snp(fit$calc_pair, cis_gene_anno = data.frame(SNP = c("rs1", "rs2"),
      GeneSymbol = c("ex1", "ex2")), snp_info = args$snp_info, gene_info = args$gene_info,
      gene_id_col = "gene_name", show_progress = FALSE, verbose = FALSE)
    pairs <- anno$gene_pair_annotated
    expect_gt(nrow(pairs), 0)
    ix <- cbind(match(pairs$med_gene, rownames(med$mat.p)),
                match(pairs$periph_cand, colnames(med$mat.p)))
    expect_equal(pairs$DANDELION_pval, unname(med$mat.p[ix]))
    expect_equal(pairs$DANDELION_qvalue, unname(med$mat.q[ix]))
    expect_true(all(pairs$DANDELION_qvalue <= 0.1))
    expect_false(any(c("MDACT_score", "MDACT_pval", "q_BH", "q_native") %in% names(pairs)))
  }
})

test_that("MDACT null limits, symmetry and CDF projection are correct", {
  cdf <- getFromNamespace(".mdact_cdf", "DANDELIONdev2")
  project <- getFromNamespace(".mdact_monotone_cdf", "DANDELIONdev2")
  fit <- getFromNamespace(".mdact_fit", "DANDELIONdev2")
  set.seed(9); a <- runif(100); b <- runif(100); tt <- c(0, 1e-8, .01, .2, .9, 1)
  for (w in list(c(alpha10=0,alpha01=0,alpha00=1), c(alpha10=1,alpha01=0,alpha00=0),
                 c(alpha10=0,alpha01=1,alpha00=0))) expect_equal(cdf(tt,a,b,w),tt,tolerance=1e-10)
  w <- c(alpha10=.3,alpha01=.2,alpha00=.4)
  expect_equal(cdf(tt,a,b,w), cdf(tt,b,a,c(alpha10=.2,alpha01=.3,alpha00=.4)))
  expect_equal(project(1:4,c(-.01,.2,.19,1.01)), c(0,.2,.2,1))
  expect_error(fit(c(.1,NA),c(.2,.3),w), "finite")
})

test_that("MDACT empty output retains numeric q and update context", {
  args <- mdact_args()
  args$p_trans[,] <- NA_real_
  fit <- suppressWarnings(do.call(dandelion, c(args, list(method = "MDACT"))))
  expect_length(fit$calc_pair$pairs_dact$DANDELION_qvalue, 0)
  expect_type(fit$calc_pair$pairs_dact$DANDELION_qvalue, "double")
  expect_true(all(is.na(fit$med_result$mat.q)))
  expect_true(is.list(fit$fdr_context))
})

test_that("MDACT PSOCK matches serial", {
  args <- mdact_args()
  serial <- suppressWarnings(do.call(dandelion, c(args, list(method="MDACT"))))
  parallel <- suppressWarnings(do.call(dandelion, c(args, list(method="MDACT",
     n_cores=2,parallel_backend="psock"))))
  expect_equal(serial$med_result, parallel$med_result)
})
test_that("analytic integrals agree with independent numerical integration", {
  f00 <- getFromNamespace("mdact_f00", "DANDELIONdev2")
  marginal <- getFromNamespace("mdact_marginal", "DANDELIONdev2")
  reference <- function(t, a, b, c) {
    integrand <- function(v) ifelse(t < (a+b)*v+c*v^2,
      pmin(1,pmax(0,(t-b*v-c*v^2)/a)),
      pmin(1,pmax(0,(-a+sqrt(pmax(0,a^2+4*c*(t-b*v))))/(2*c))))
    integrate(integrand,0,1,subdivisions=2000L,rel.tol=1e-9,abs.tol=1e-11)$value
  }
  t <- c(1e-8,1e-5,.001,.01,.1,.4,.85)
  expect_equal(f00(t,.2,.3,.4),vapply(t,reference,numeric(1),.2,.3,.4),tolerance=2e-9)
  set.seed(813); b <- runif(100)
  for (w in list(c(.2,.3,.4),c(0,.4,.6),c(.4,0,.6),c(.3,.7,0))) {
    for (t in c(.001,.1,.6)) {
      ref <- mean(vapply(b,function(v) {
        f <- function(u) w[1]*u+w[2]*v+w[3]*max(u,v)^2-t
        if (f(0) > 0) return(0)
        if (f(1) <= 0) return(1)
        uniroot(f,c(0,1),tol=1e-12)$root
      },numeric(1)))
      expect_equal(marginal(t,b,w[1],w[2],w[3]),ref,tolerance=1e-9)
    }
  }
})

test_that("failed MDACT exposures never silently switch methods", {
  args <- mdact_args()
  args$p_trans[-1,] <- NA_real_
  expect_warning(fit <- do.call(dandelion,c(args,list(method="MDACT"))), "MDACT failed")
  expect_true(all(fit$med_result$diagnostics$status == "failed"))
  expect_true(all(is.na(fit$med_result$mat.q)))
  expect_true(all(fit$med_result$mat.sig == 0L))
  expect_length(fit$calc_pair$pairs_dact$DANDELION_qvalue,0)
})
