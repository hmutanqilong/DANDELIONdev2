# Run with: Rscript gbat_pipeline.R /path/to/plink /path/to/new_output_directory
library(DANDELIONdev2)
library(dplyr)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript gbat_pipeline.R PLINK_PATH NEW_OUTPUT_DIR")
example_dir <- system.file("extdata", "gbat", package = "DANDELIONdev2")
expr <- readRDS(file.path(example_dir, "gene_expr.rds"))
gene_info <- read.table(file.path(example_dir, "gene_info.txt"), header = TRUE) %>%
  mutate(tss = start) # The synthetic upstream fixture explicitly uses start as its anchor.
covariates <- as.matrix(read.table(file.path(example_dir, "covariates.txt"), header = TRUE, row.names = 1))

set.seed(2718)
gbat_result <- run_gbat(expr, gene_info, covariates = covariates,
  genotype_dir = example_dir, output_dir = args[2], gene_col = "gene_id",
  plink_path = args[1], chromosomes = 1:5, num_sv = 3)

input <- as_dandelion_input(gbat_result)
print(input$audit)
if (!length(input$periph_candidates)) stop("No predictors passed GBAT QC.")

# Synthetic burden values demonstrate the interface only, not disease biology.
set.seed(314)
burden <- setNames(runif(nrow(input$p_trans)), rownames(input$p_trans))
fit <- dandelion(p_trans = input$p_trans, p_burden = burden,
  gene_info = input$gene_info, gene_id_col = input$gene_id_col,
  periph_candidates = input$periph_candidates, periph_mode = "GENE",
  method = "DACT", show_progress = FALSE)
annotated <- annotation_gene(fit$calc_pair, gene_info = input$gene_info,
  gene_id_col = input$gene_id_col, symbol_col = input$gene_id_col, show_progress = FALSE)
chains <- find_gene_chain(annotated, table = "pairs_annotated")
saveRDS(list(fit = fit, annotation = annotated, chains = chains),
        file.path(args[2], "dandelion_simulated_burden.rds"))
