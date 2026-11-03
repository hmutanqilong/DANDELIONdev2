test_that("DACT accepts zero P-values in both margins and exposure modes", {
  for (mode in c("GENE", "SNP")) {
    for (margin in c("trans", "burden")) {
      args <- mdact_args(mode)
      if (margin == "trans") args$p_trans[1, 1] <- 0 else args$p_burden$p_value[1] <- 0
      reference <- args
      if (margin == "trans") {
        reference$p_trans[1, 1] <- .Machine$double.xmin
      } else {
        reference$p_burden$p_value[1] <- .Machine$double.xmin
      }

      actual <- suppressWarnings(do.call(med_gene, args))
      expected <- do.call(med_gene, reference)
      expect_true(all(is.finite(actual$mat.p[!is.na(args$p_trans)])))
      expect_equal(actual, expected)
    }
  }
})

test_that("DACT treats unit P-values as near-one probabilities", {
  for (mode in c("GENE", "SNP")) {
    for (margin in c("trans", "burden")) {
      args <- mdact_args(mode)
      if (margin == "trans") args$p_trans[1, 1] <- 1 else args$p_burden$p_value[1] <- 1
      reference <- args
      if (margin == "trans") {
        reference$p_trans[1, 1] <- 1 - 1e-15
      } else {
        reference$p_burden$p_value[1] <- 1 - 1e-15
      }

      actual <- do.call(med_gene, args)
      expected <- do.call(med_gene, reference)
      expect_true(all(is.finite(actual$mat.p[!is.na(args$p_trans)])))
      expect_equal(actual, expected)
    }
  }
})


test_that("DACT requires at least two finite distal targets per exposure", {
  for (mode in c("GENE", "SNP")) {
    for (n_valid in 0:2) {
      args <- mdact_args(mode)
      args$p_trans[,] <- NA_real_
      if (n_valid > 0L) args$p_trans[seq_len(n_valid), 1] <- c(0.2, 0.7)[seq_len(n_valid)]
      args$p_burden$p_value[1:2] <- c(0.4, 0.8)

      result <- do.call(med_gene, args)
      expect_equal(sum(is.finite(result$mat.p)), if (n_valid < 2L) 0L else 2L)
      expect_identical(result$periph_candidate,
        if (n_valid < 2L) character() else args$periph_candidates[1])
    }
  }
})

test_that("DACT counts valid targets after cis exclusion", {
  for (mode in c("GENE", "SNP")) {
    args <- mdact_args(mode)
    args$p_trans[,] <- NA_real_
    args$p_trans[1:2, 1] <- c(0.2, 0.7)
    args$p_burden$p_value[1:2] <- c(0.4, 0.8)
    args$gene_info$Chromosome[1] <- "chr1"

    result <- do.call(med_gene, args)
    expect_true(all(is.na(result$mat.p)))
    expect_length(result$periph_candidate, 0L)
  }
})


test_that("DACT skips a single valid target before estimating null proportions", {
  scan <- med_gene
  environment(scan) <- new.env(parent = environment(med_gene))
  environment(scan)$.nonnull_prop_est <- function(...) {
    stop("Null proportions must not be estimated from a single target.")
  }
  for (mode in c("GENE", "SNP")) {
    args <- mdact_args(mode)
    args$p_trans[,] <- NA_real_
    args$p_trans[1, 1] <- 0.2
    expect_no_error(do.call(scan, args))
  }
})


test_that("DACT skips zero null weight before qvalue adjustment", {
  calls <- 0L
  local_mocked_bindings(qvalue = function(...) {
    calls <<- calls + 1L
    stop("qvalue must not receive undefined DACT scores.")
  }, .package = "qvalue")
  scan <- med_gene
  environment(scan) <- new.env(parent = environment(med_gene))
  environment(scan)$.nonnull_prop_est <- function(...) 1
  for (mode in c("GENE", "SNP")) {
    result <- do.call(scan, mdact_args(mode))
    expect_true(all(is.na(result$mat.p)))
    expect_true(all(result$mat.sig == 0L))
    expect_length(result$periph_candidate, 0L)
  }
  expect_identical(calls, 0L)
})

