library(DANDELIONdev2)
library(DANDELIONdev)
library(dplyr)
strip_meta <- function(x) {
  if (!is.list(x) || is.data.frame(x)) return(x)
  if ("timestamp" %in% names(x)) x$timestamp <- NULL
  lapply(x, strip_meta)
}
rows <- list()
for (mode in c("GENE", "SNP")) {
  path <- file.path("../DANDELIONdev/.validation/results",
                    if (mode == "GENE") "gene_level" else "snp_level", "prepared_inputs.rds")
  args <- readRDS(path)
  # Keep the complete target universe; select three peripheral candidates for regression.
  chosen <- intersect(args$periph_candidates, colnames(args$p_trans))[1:3]
  args$p_trans <- args$p_trans[, chosen, drop = FALSE]
  args$periph_candidates <- chosen
  args$n_cores <- 1
  args$show_progress <- FALSE
  args$verbose <- FALSE
  cat(mode, "targets:", nrow(args$p_trans), "; predictors:", paste(chosen, collapse = ", "), "\n")
  for (method in c("DACT", "MDACT")) {
    args$method <- method
    old <- do.call(DANDELIONdev::dandelion, args)
    new <- do.call(DANDELIONdev2::dandelion, args)
    comparison <- all.equal(strip_meta(old), strip_meta(new), tolerance = 1e-12)
    if (!isTRUE(comparison)) stop(paste(mode, method, paste(comparison, collapse = "; ")))
    rows[[length(rows) + 1L]] <- data.frame(mode = mode, method = method,
      targets = nrow(args$p_trans), predictors = ncol(args$p_trans),
      pairs = nrow(new$calc_pair$pairs_dact), comparison = "equal at 1e-12")
    cat("PASS:", mode, method, "\n")
    if (method == "MDACT") {
      args$n_cores <- 2
      args$parallel_backend <- "psock"
      parallel_fit <- do.call(DANDELIONdev2::dandelion, args)
      stopifnot(isTRUE(all.equal(strip_meta(new), strip_meta(parallel_fit), tolerance = 1e-12)))
      cat("PASS:", mode, "new-package PSOCK agrees with serial\n")
      args$n_cores <- 1
    }
  }
}
summary <- rows %>% bind_rows()
write.table(summary, ".validation/mediation-regression.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
print(summary)
# Existing numerical source bodies must match the independent original snapshot.
for (f in c("main_function.R", "helper_function.R", "mdact.R", "pipeline_function.R", "update_fdr.R")) {
  old <- readLines(file.path(".validation/baseline-source/R", f))
  new <- readLines(file.path("R", f))
  stopifnot(identical(parse(text = old, keep.source = FALSE),
                      parse(text = gsub("DANDELIONdev2", "DANDELIONdev", new, fixed = TRUE), keep.source = FALSE)))
}
cat("PASS: all five mediation source modules are expression-identical after package-name substitution.\n")
