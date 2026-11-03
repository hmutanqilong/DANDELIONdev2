gbat_fixture <- function() {
  p1 <- matrix(c(0.9, 0.01, NA, 0.4, 0.7, 0.2), 3, 2,
               dimnames = list(c("t1", "t2", "r1"), c("r1", "r2")))
  p2 <- matrix(c(0.6, 0.03, 0.8), 3, 1,
               dimnames = list(c("r1", "t2", "t1"), "r3"))
  info <- data.frame(gene_id = c("t1", "t2", "r1", "r2", "r3"),
    Chromosome = c("chr3", "chr4", "chr1", "chr1", "chr2"),
    start = 100:104, end = 200:204, strand = c("+", "-", "+", "-", "+"))
  list(p_trans = list("1" = p1, "2" = p2), gene_info = info,
       h2g = data.frame(gene_id = c("r3", "r1", "r2"), h2g = c(0.3, 0.2, -0.1)),
       pearson_r = data.frame(gene = c("r2", "r3", "r1"), pearsonR = c(0.5, 0.4, 0.3)),
       parameters = list(gene_col = "gene_id"))
}

test_that("GBAT conversion aligns target IDs and applies QC without significance filtering", {
  x <- gbat_fixture()
  y <- as_dandelion_input(x)
  expect_identical(dimnames(y$p_trans), list(c("t1", "t2", "r1"), c("r1", "r3")))
  expect_equal(y$p_trans[, "r3"], c(t1 = 0.8, t2 = 0.03, r1 = 0.6))
  expect_equal(y$p_trans["t1", "r1"], 0.9)
  expect_true(is.na(y$p_trans["r1", "r1"]))
  expect_identical(y$periph_mode, "GENE")
  expect_true("r2" %in% y$audit$gene[y$audit$status != "retained"])
})

test_that("GBAT conversion rejects missing QC, duplicate IDs and invalid P", {
  x <- gbat_fixture()
  x$h2g <- NULL
  expect_error(as_dandelion_input(x), "h2g")
  x <- gbat_fixture()
  x$h2g <- x$h2g[-2, ]
  expect_error(as_dandelion_input(x), "QC")
  x <- gbat_fixture()
  colnames(x$p_trans[[2]]) <- "r1"
  expect_error(as_dandelion_input(x), "Duplicate")
  x <- gbat_fixture()
  x$p_trans[[1]][1, 1] <- 1.1
  expect_error(as_dandelion_input(x), "P.values|p.values")
})

test_that("GBAT conversion preserves untested targets and empty results", {
  x <- gbat_fixture()
  x$p_trans[[2]] <- x$p_trans[[2]][-1, , drop = FALSE]
  y <- as_dandelion_input(x)
  expect_true(is.na(y$p_trans["r1", "r3"]))
  x$pearson_r$pearsonR <- 0.1
  y <- as_dandelion_input(x)
  expect_identical(dim(y$p_trans), c(3L, 0L))
  expect_length(y$periph_candidates, 0)
})

test_that("GBAT coordinates use negative-strand TSS explicitly", {
  info <- gbat_fixture()$gene_info
  y <- DANDELIONdev2:::.gbat_gene_info(info, "gene_id", require_tss = TRUE)
  expect_equal(y$tss, c(100, 201, 102, 203, 104))
  info$strand <- NULL
  expect_error(DANDELIONdev2:::.gbat_gene_info(info, "gene_id", require_tss = TRUE), "tss|strand")
  info$tss <- info$end
  expect_equal(DANDELIONdev2:::.gbat_gene_info(info, "gene_id", TRUE)$tss, info$end)
})

test_that("trans testing has named target rows even with no predictor", {
  expr <- matrix(seq_len(30), 10, 3, dimnames = list(paste0("s", 1:10), c("a", "b", "c")))
  blup <- matrix(numeric(), 10, 0, dimnames = list(rownames(expr), character()))
  p <- compute_trans_pvals(expr, blup, data.frame(gene = character(), pearsonR = numeric()), num_sv = 0)
  expect_identical(dim(p), c(3L, 0L))
  expect_identical(rownames(p), colnames(expr))
})

test_that("sample identities align by name and duplicates fail", {
  expr <- matrix(seq_len(12), 4, 3, dimnames = list(c("a", "b", "c", "d"), c("g1", "g2", "g3")))
  cov <- matrix(c(4, 2, 1, 3), 4, 1, dimnames = list(c("d", "b", "a", "c"), "age"))
  aligned <- DANDELIONdev2:::.gbat_align_samples(cov, rownames(expr), "covariates")
  expect_equal(as.numeric(aligned), 1:4)
  rownames(cov)[2] <- "d"
  expect_error(DANDELIONdev2:::.gbat_align_samples(cov, rownames(expr), "covariates"), "unique")
})

test_that("SVA reporting zero estimated factors is explicit and preserves sample shape", {
  skip_if_not_installed("sva")
  testthat::local_mocked_bindings(sva = function(...) list(sv = rep(0, 10), n.sv = 0), .package = "sva")
  expr <- matrix(seq_len(40), 10, 4, dimnames = list(paste0("s", 1:10), letters[1:4]))
  expect_warning(sv <- compute_svs(expr, 2), "estimated zero")
  expect_identical(dim(sv), c(10L, 0L))
  expect_identical(rownames(sv), rownames(expr))
})

test_that("failed trans fits are NA with explicit diagnostics", {
  expr <- matrix(seq_len(40), 10, 4, dimnames = list(paste0("s", 1:10), letters[1:4]))
  blup <- matrix(rep(1, 10), 10, 1, dimnames = list(rownames(expr), "a"))
  expect_warning(p <- compute_trans_pvals(expr, blup, data.frame(gene = "a", pearsonR = 0.5), 0), "variance is zero")
  expect_true(all(is.na(p)))
  expect_equal(attr(p, "diagnostics")$status, "failed")
})

test_that("raw count normalization supports custom gene IDs and single genes", {
  skip_if_not_installed("limma")
  skip_if_not_installed("RNOmni")
  counts <- matrix(c(10, 20, 30, 40), 1, 4, dimnames = list("a", paste0("s", 1:4)))
  info <- data.frame(gene_id = "a", Chromosome = "chr1", start = 1, end = 10, length = 10)
  out <- normalize_counts(counts, info, gene_col = "gene_id")
  expect_identical(dim(out$expr), c(4L, 1L))
  expect_identical(dimnames(out$expr), list(colnames(counts), "a"))
  info$length <- 0
  expect_error(normalize_counts(counts, info, gene_col = "gene_id"), "positive")
})

test_that("legacy GBAT files convert without changing IDs", {
  x <- gbat_fixture()
  path <- tempfile("gbat-files-")
  dir.create(path)
  on.exit(unlink(path, recursive = TRUE), add = TRUE)
  for (chr in names(x$p_trans)) {
    p <- x$p_trans[[chr]]
    write.table(p, file.path(path, paste0("cor_chr", chr, ".txt")), quote = FALSE)
    h <- x$h2g[x$h2g$gene_id %in% colnames(p), ]
    pr <- x$pearson_r[x$pearson_r$gene %in% colnames(p), ]
    write.table(h, file.path(path, paste0("chr", chr, "_h2g.txt")), row.names = FALSE)
    write.table(pr, file.path(path, paste0("pearsonR_chr", chr, ".txt")), row.names = FALSE)
  }
  expect_equal(as_dandelion_input(path, x$gene_info, "gene_id"), as_dandelion_input(x))
})

test_that("PED reading preserves sample identity and missing genotypes", {
  path <- tempfile("ped-")
  writeLines(c("1 rs1 0 100", "1 rs2 0 200"), paste0(path, ".map"))
  writeLines(c("00 001 0 0 1 -9 1 2 0 0", "00 002 0 0 2 -9 2 2 1 1"), paste0(path, ".ped"))
  on.exit(unlink(paste0(path, c(".map", ".ped"))), add = TRUE)
  out <- DANDELIONdev2:::.read_plink_ped(paste0(path, ".ped"), paste0(path, ".map"))
  expect_identical(out$fam[[2]], c("001", "002"))
  expect_true(is.na(out$W[1, 2]))
  expect_true(all(is.finite(DANDELIONdev2:::.normalize_genotypes(out$W))))
})

test_that("failed external command cannot consume stale PLINK output", {
  path <- tempfile("plink-fail-")
  dir.create(path)
  on.exit(unlink(path, recursive = TRUE), add = TRUE)
  writeLines("", file.path(path, "chr1_QCed.bed"))
  writeLines("1 rs1 0 100 A G", file.path(path, "chr1_QCed.bim"))
  writeLines(paste(1:4, paste0("s", 1:4), "0 0 1 -9"), file.path(path, "chr1_QCed.fam"))
  writeLines("stale", file.path(path, "chr1.ped"))
  info <- data.frame(gene = "g", chr = "chr1", start = 100, end = 110, tss = 100)
  expr <- matrix(1:4, 4, 1, dimnames = list(paste0("s", 1:4), "g"))
  executable <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  expect_error(run_cvblup(1, info, path, expr, plink_path = executable, work_dir = path), "PLINK failed")
  expect_identical(readLines(file.path(path, "chr1.ped")), "stale")
})

test_that("declared genome build conflicts fail before analysis", {
  x <- gbat_fixture()
  x$parameters$genome_build <- "hg38"
  attr(x$gene_info, "genome_build") <- "hg19"
  expect_error(as_dandelion_input(x), "Genome build mismatch")
})

test_that("GBAT conversion produces inputs compatible with both mediation methods", {
  args <- mdact_args("GENE")
  x <- list(p_trans = list("1" = args$p_trans), gene_info = args$gene_info,
    h2g = data.frame(gene_name = colnames(args$p_trans), h2g = 0.2),
    pearson_r = data.frame(gene = colnames(args$p_trans), pearsonR = 0.5),
    parameters = list(gene_col = "gene_name"))
  input <- as_dandelion_input(x)
  for (method in c("DACT", "MDACT")) {
    if (method == "MDACT" && !requireNamespace("HDMT", quietly = TRUE)) next
    direct <- do.call(med_gene, c(args, list(method = method)))
    args$p_trans <- input$p_trans
    args$gene_info <- input$gene_info
    converted <- do.call(med_gene, c(args, list(method = method)))
    expect_equal(converted, direct, tolerance = 1e-12)
  }
})

test_that("standalone GBAT discovery accepts canonical annotation and inclusive cutoff", {
  x <- gbat_fixture()
  p <- x$p_trans[[1]][, "r1", drop = FALSE]
  pairs <- get_sig_genes(list(p), x$gene_info, cutoff = 0.01, gene_col = "gene_id")
  expect_s3_class(pairs, "data.frame")
  expect_identical(pairs$target_gene, "t2")
  empty <- get_sig_genes(list(p), x$gene_info, cutoff = NA_real_, gene_col = "gene_id")
  expect_s3_class(empty, "data.frame")
  expect_equal(nrow(empty), 0)
})

test_that("standalone GBAT FDR retains zero P values", {
  set.seed(812)
  values <- c(rep(0, 20), runif(400))
  expected <- qvalue::qvalue(values)
  cutoff <- max(expected$pvalues[expected$qvalues <= 0.1])
  expect_equal(unname(compute_qvals(list(values), 0.1)), cutoff)
  expect_error(compute_qvals(list(c(values, -1))), "P.values")
})

test_that("REML errors do not manufacture a heritability or BLUP", {
  plink <- Sys.getenv("DANDELION_PLINK")
  if (!nzchar(plink) || !file.exists(plink)) skip("PLINK integration test requires DANDELION_PLINK.")
  path <- system.file("extdata", "gbat", package = "DANDELIONdev2")
  expr <- readRDS(file.path(path, "gene_expr.rds"))[, 1, drop = FALSE]
  info <- read.table(file.path(path, "gene_info.txt"), header = TRUE)
  info <- info[match(colnames(expr), info$gene_id), , drop = FALSE]
  info$tss <- info$start
  testthat::local_mocked_bindings(aiML = function(...) stop("synthetic REML failure"), .package = "DANDELIONdev2")
  expect_warning(out <- run_cvblup(1, info, path, expr, gene_col = "gene_id", plink_path = plink),
                 "synthetic REML failure")
  expect_true(all(is.na(out$blup)))
  expect_true(all(is.na(out$h2g$h2g)))
  expect_false(any(out$h2g$converged))
  expect_identical(out$diagnostics$status, "failed")
})

test_that("legacy imports preserve all-NA, empty and leading-zero gene IDs", {
  for (scenario in c("all_na", "empty", "leading_zero")) {
    x <- gbat_fixture()
    if (scenario == "all_na") {
      x$p_trans <- lapply(x$p_trans, function(p) { p[] <- NA_real_; p })
      x$h2g$h2g[] <- NA_real_
      x$pearson_r$pearsonR[] <- NA_real_
    } else if (scenario == "empty") {
      x$p_trans <- lapply(x$p_trans, function(p) p[, FALSE, drop = FALSE])
      x$h2g <- x$h2g[FALSE, ]
      x$pearson_r <- x$pearson_r[FALSE, ]
    } else {
      mapping <- setNames(sprintf("%03d", 1:5), x$gene_info$gene_id)
      x$gene_info$gene_id <- unname(mapping[x$gene_info$gene_id])
      x$h2g$gene_id <- unname(mapping[x$h2g$gene_id])
      x$pearson_r$gene <- unname(mapping[x$pearson_r$gene])
      x$p_trans <- lapply(x$p_trans, function(p) {
        dimnames(p) <- list(unname(mapping[rownames(p)]), unname(mapping[colnames(p)]))
        p
      })
    }
    path <- tempfile("gbat-import-")
    dir.create(path)
    for (chr in names(x$p_trans)) {
      p <- x$p_trans[[chr]]
      write.table(p, file.path(path, paste0("cor_chr", chr, ".txt")), quote = FALSE, col.names = NA)
      write.table(x$h2g[x$h2g$gene_id %in% colnames(p), ],
        file.path(path, paste0("chr", chr, "_h2g.txt")), row.names = FALSE, quote = FALSE)
      write.table(x$pearson_r[x$pearson_r$gene %in% colnames(p), ],
        file.path(path, paste0("pearsonR_chr", chr, ".txt")), row.names = FALSE, quote = FALSE)
    }
    actual <- as_dandelion_input(path, x$gene_info, "gene_id")
    expected <- as_dandelion_input(x)
    expect_equal(actual, expected)
    expect_identical(nrow(actual$p_trans), 3L)
    unlink(path, recursive = TRUE)
  }
})

test_that("explicit nonconvergence cannot pass GBAT conversion", {
  x <- gbat_fixture()
  x$h2g$converged <- c(TRUE, FALSE, TRUE)
  out <- as_dandelion_input(x)
  expect_false("r1" %in% out$periph_candidates)
  expect_equal(out$audit$status[out$audit$gene == "r1"], "nonconverged")
  expect_equal(out$audit$fit_status[out$audit$gene == "r1"], "failed")
  x$h2g$converged <- NULL
  out <- as_dandelion_input(x)
  expect_true("r1" %in% out$periph_candidates)
  expect_true(all(out$audit$fit_status == "not_reported"))
})
