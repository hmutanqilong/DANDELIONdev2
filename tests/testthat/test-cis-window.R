for (method in c("DACT", "MDACT")) {
  test_that(paste(method, "excludes targets covering the entire cis window"), {
    if (method == "MDACT") skip_if_not_installed("HDMT", minimum_version = "1.0.5")
    for (mode in c("GENE", "SNP")) {
      args <- mdact_args(mode)
      args$method <- method
      args$dist <- 50000
      args$gene_info$Chromosome[401:402] <- c("chr1", "chr3")
      args$gene_info$start[401:402] <- 1000000
      args$gene_info$end[401:402] <- 1001000
      args$snp_info$SNPChr <- c("chr1", "chr3")
      args$snp_info$SNPPos <- 1000000
      window_end <- if (mode == "GENE") 1051000 else 1050000

      # Covering, exactly matching, contained, boundary-touching and other-chromosome targets.
      args$gene_info$Chromosome[1:5] <- "chr1"
      args$gene_info$start[1:6] <- c(900000, 950000, 990000, 940000, window_end, 900000)
      args$gene_info$end[1:6] <- c(1100000, window_end, 1000010, 950000, window_end + 10000, 1100000)
      reference <- args
      reference$p_trans[1:3, 1] <- NA_real_

      actual <- do.call(med_gene, args)
      expected <- do.call(med_gene, reference)
      expect_true(all(is.na(actual$mat.p[1:3, 1])))
      expect_true(all(actual$mat.sig[1:3, 1] == 0L))
      expect_true(all(is.finite(actual$mat.p[4:6, 1])))
      expect_equal(actual, expected)
    }
  })
}

