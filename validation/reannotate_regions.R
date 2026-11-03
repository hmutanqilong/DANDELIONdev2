# Re-annotate saved 0.1.3 results; no statistical fitting is performed.
.libPaths(c(".validation/region-library", ".validation/library", .libPaths()))
library(DANDELIONdev2)
library(data.table)
library(dplyr)
stopifnot(as.character(packageVersion("DANDELIONdev2")) == "0.1.4")
outroot <- ".validation/results/region_v014"
dir.create(outroot, recursive = TRUE, showWarnings = FALSE)
src <- parse("../DANDELION_debug/audit_20261026/upstream_comparison/upstream_current.R")
sel <- vapply(src, function(x) is.call(x) && identical(x[[1]], as.name("<-")) &&
  identical(x[[2]], as.name("combine_gene_loci")), logical(1))
stopifnot(sum(sel) == 1L)
eval(src[sel])
without_region <- function(x) {
  if (is.data.frame(x)) return(x[setdiff(names(x), "region")])
  if (!is.list(x)) return(x)
  lapply(x, without_region)
}
canonical <- function(x, delim) vapply(strsplit(x, delim, fixed = TRUE),
  function(v) paste(sort(unique(trimws(v))), collapse = "|"), character(1))
summaries <- list()
for (mode in c("gene_level", "snp_level")) {
  input_dir <- file.path(".validation/results", mode)
  args <- readRDS(file.path(input_dir, "prepared_inputs.rds"))
  info <- args$gene_info
  gene_id_col <- args$gene_id_col
  snp_info <- args$snp_info
  rm(args); gc()
  dest <- file.path(outroot, mode)
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  ref <- getFromNamespace(".normalize_ref_table", "DANDELIONdev2")(info, ref_id_col = gene_id_col)
  ref <- ref[!duplicated(ref$gene_name), , drop = FALSE]
  if (mode == "snp_level") cis <- readRDS(file.path(input_dir, "cis_gene_anno.rds"))
  methods <- c("dact", "mdact", if (mode == "gene_level") "mdact005" else "mdact001")
  for (method in methods) {
    old <- readRDS(file.path(input_dir, paste0(method, "_annotated.rds")))
    new <- if (mode == "gene_level") {
      annotation_gene(old, gene_info = info, gene_id_col = gene_id_col, symbol_col = "gene_name",
        show_progress = FALSE, verbose = FALSE)
    } else {
      annotation_snp(old, cis_gene_anno = cis, snp_info = snp_info,
        gene_info = info, gene_id_col = gene_id_col, show_progress = FALSE, verbose = FALSE)
    }
    # Exact equality covers P/q values, row order, schemas, metadata and annotations.
    stopifnot(identical(without_region(old), without_region(new)))
    p <- new$gene_pair_annotated
    upstream_input <- p
    upstream_input$gene1 <- p$periph_anno
    upstream <- combine_gene_loci(upstream_input, ref)
    stopifnot(identical(p$region, canonical(upstream$region, ", ")))
    summary <- data.frame(mode = mode, method = method, pairs = nrow(p),
      DPG = length(unique(p$med_gene)), old_regions = length(unique(old$gene_pair_annotated$region)),
      new_regions = length(unique(p$region)),
      changed_pairs = sum(old$gene_pair_annotated$region != p$region))
    summaries[[paste(mode, method)]] <- summary
    saveRDS(new, file.path(dest, paste0(method, "_annotated.rds")))
    fwrite(p, file.path(dest, paste0(method, "_gene_pairs.tsv")), sep = "\t")
    cat("PASS:", mode, method, "- only region changed; upstream membership and dev labels agree\n")
  }
}
summary <- rbindlist(summaries)
fwrite(summary, file.path(outroot, "summary.tsv"), sep = "\t")
capture.output(sessionInfo(), file = file.path(outroot, "sessionInfo.txt"))
print(summary)
