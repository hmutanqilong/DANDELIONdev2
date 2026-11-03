mdact_args <- function(mode = "GENE") {
  set.seed(431)
  ids <- paste0("g", seq_len(400))
  a <- runif(400); b <- runif(400)
  a[1:25] <- seq_len(25) * 1e-7
  b[1:25] <- seq_len(25) * 2e-7
  a[100] <- NA_real_
  p <- cbind(a, rev(a))
  rownames(p) <- ids
  colnames(p) <- if (mode == "GENE") c("ex1", "ex2") else c("rs1", "rs2")
  list(p_trans = p, p_burden = data.frame(gene_name = ids, p_value = b),
       gene_info = data.frame(gene_name = c(ids, "ex1", "ex2"),
         Chromosome = c(rep("chr2", 400), "chr1", "chr1"),
         start = seq_len(402) * 100L, end = seq_len(402) * 100L + 20L),
       gene_id_col = "gene_name", periph_candidates = colnames(p),
       periph_mode = mode, burden_p_col = "p_value", target_fdr = 0.1,
       snp_info = data.frame(SNP = c("rs1", "rs2"), SNPChr = "chr1", SNPPos = c(100L, 200L)),
       show_progress = FALSE, verbose = FALSE)
}
