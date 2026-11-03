library(DANDELIONdev2)
library(dplyr)
root <- normalizePath(".validation/gbat-upstream")
example <- file.path(root, "example")
args <- commandArgs(trailingOnly = TRUE)
output_root <- if (length(args)) args[1] else file.path(".validation", paste0("gbat-check-", format(Sys.time(), "%Y%m%d-%H%M%S")))
out <- file.path(output_root, "integrated")
reference_dir <- file.path(output_root, "upstream")
expr <- readRDS(file.path(example, "gene_expr.rds"))
info <- read.table(file.path(example, "gene_info.txt"), header = TRUE)
# The upstream synthetic example defines its prediction anchor as start.
info$tss <- info$start
cov <- as.matrix(read.table(file.path(example, "covariates.txt"), header = TRUE, row.names = 1))
cat("Example dimensions:", dim(expr), "\n")
set.seed(2718)
fit <- run_gbat(expr, info, covariates = cov, genotype_dir = example, output_dir = out,
                gene_col = "gene_id", plink_path = normalizePath(".validation/tools/plink/plink.exe"),
                chromosomes = 1:5, num_sv = 3)
input <- as_dandelion_input(fit)
stopifnot(nrow(input$p_trans) == ncol(expr), ncol(input$p_trans) > 0)
print(table(fit$diagnostics$stage, fit$diagnostics$status))
cat("Retained:", ncol(input$p_trans), "predictors; finite P values:", sum(is.finite(input$p_trans)), "\n")
stopifnot(identical(as_dandelion_input(out), input))
# Synthetic trait evidence is for plumbing validation, not a biological finding.
set.seed(314)
burden <- setNames(runif(nrow(input$p_trans)), rownames(input$p_trans))
for (method in c("DACT", "MDACT")) {
  fit_med <- dandelion(p_trans = input$p_trans, p_burden = burden, gene_info = input$gene_info,
    gene_id_col = input$gene_id_col, periph_candidates = input$periph_candidates,
    periph_mode = input$periph_mode, method = method, show_progress = FALSE, verbose = FALSE)
  saveRDS(fit_med, file.path(out, paste0("mediation_", method, "_simulated_burden.rds")))
  cat(method, "completed; pairs:", nrow(fit_med$calc_pair$pairs_dact), "\n")
}
# A separate upstream environment prevents accidental calls to the integrated code.
upstream <- new.env(parent = globalenv())
for (f in list.files(file.path(root, "R"), full.names = TRUE)) sys.source(f, envir = upstream)
set.seed(2718)
old <- upstream$run_gbat(expr, info, covariates = cov, genotype_dir = example,
  output_dir = reference_dir, gene_col = "gene_id",
  plink_path = normalizePath(".validation/tools/plink/plink.exe"), chromosomes = 1:5, num_sv = 3)
for (chr in as.character(1:5)) {
  old_p <- as.matrix(read.table(file.path(reference_dir, paste0("cor_chr", chr, ".txt")),
                               header = TRUE, row.names = 1, check.names = FALSE))
  new_p <- fit$p_trans[[chr]]
  attr(new_p, "diagnostics") <- NULL
  stopifnot(isTRUE(all.equal(new_p, old_p, tolerance = 1e-12)))
  successful <- fit$diagnostics %>% filter(stage == "cvblup", status == "ok") %>% pull(gene)
  genes <- intersect(successful, colnames(fit$blup_results[[chr]]))
  stopifnot(isTRUE(all.equal(unname(fit$blup_results[[chr]][, genes, drop = FALSE]),
    unname(old$blup_results[[chr]][, genes, drop = FALSE]), tolerance = 1e-12)))
}
# SmartSVA is stochastic: compare the same predictor with the same seed.
gene <- input$periph_candidates[1]
chr <- as.character(sub("chr", "", info$chr[match(gene, info$gene_id)]))
blup <- fit$blup_results[[chr]][, gene, drop = FALSE]
pr <- compute_pearson_r(blup, expr)
set.seed(123)
a <- compute_trans_pvals(expr, blup, pr, num_sv = 3)
set.seed(123)
b <- upstream$compute_trans_pvals(expr, blup, pr, num_sv = 3)
attr(a, "diagnostics") <- NULL
stopifnot(isTRUE(all.equal(a, b, tolerance = 1e-12)))
cat("PASS: upstream successful BLUP paths and seeded trans test agree at 1e-12.\n")
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
