# Recommended invocation from package root:
#   source("data-raw/build_gene_position_default.R")
# Alternative:
#   Rscript data-raw/build_gene_position_default.R /path/to/DANDELIONdev2
# Outputs:
#   data/gene_position_hg19.rda
#   data/gene_position_hg38.rda

script_dir <- local({
  args_all <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args_all, value = TRUE)
  if (length(file_arg) > 0L) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = TRUE)))
  }
  frames <- sys.frames()
  ofiles <- vapply(
    frames,
    function(x) {
      if (!is.null(x$ofile)) as.character(x$ofile) else NA_character_
    },
    character(1)
  )
  ofiles <- ofiles[!is.na(ofiles) & nzchar(ofiles)]
  if (length(ofiles) > 0L) {
    dirname(normalizePath(ofiles[length(ofiles)], mustWork = TRUE))
  } else {
    normalizePath(getwd(), mustWork = TRUE)
  }
})

source(file.path(script_dir, "build_gene_position_common.R"))

args <- commandArgs(trailingOnly = TRUE)
package_root <- normalizePath(
  if (length(args) >= 1) args[1] else file.path(script_dir, ".."),
  mustWork = FALSE
)
cache_dir <- file.path(package_root, "data-raw", "cache")

default_specs <- list(
  hg19 = list(
    url = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_19/gencode.v19.annotation.gtf.gz",
    cache = file.path(cache_dir, "gencode.v19.annotation.gtf.gz"),
    object = "gene_position_hg19"
  ),
  hg38 = list(
    url = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_26/gencode.v26.annotation.gtf.gz",
    cache = file.path(cache_dir, "gencode.v26.annotation.gtf.gz"),
    object = "gene_position_hg38"
  )
)

for (build in names(default_specs)) {
  spec <- default_specs[[build]]
  gtf_path <- download_gencode_gtf(spec$url, spec$cache)
  tbl <- build_gene_position_table(gtf_path, build = build)
  save_gene_position_object(tbl, spec$object, package_root = package_root, subdir = "data")
  message(sprintf("Saved %s to %s.", spec$object, file.path(package_root, "data")))
}
