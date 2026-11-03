# Recommended invocation from package root:
#   source("data-raw/build_gene_position_v48.R")
# Alternative:
#   Rscript data-raw/build_gene_position_v48.R /path/to/DANDELIONdev2
# Outputs:
#   data-raw/output/gene_position_hg19_v48.rda
#   data-raw/output/gene_position_hg38_v48.rda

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

v48_specs <- list(
  hg38 = list(
    url = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_48/gencode.v48.annotation.gtf.gz",
    cache = file.path(cache_dir, "gencode.v48.annotation.gtf.gz"),
    object = "gene_position_hg38_v48"
  ),
  hg19 = list(
    url = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_48/GRCh37_mapping/gencode.v48lift37.annotation.gtf.gz",
    cache = file.path(cache_dir, "gencode.v48lift37.annotation.gtf.gz"),
    object = "gene_position_hg19_v48"
  )
)

for (build in names(v48_specs)) {
  spec <- v48_specs[[build]]
  gtf_path <- download_gencode_gtf(spec$url, spec$cache)
  tbl <- build_gene_position_table(gtf_path, build = build)
  save_gene_position_object(
    tbl,
    spec$object,
    package_root = package_root,
    subdir = file.path("data-raw", "output")
  )
  message(sprintf("Saved %s to %s.", spec$object, file.path(package_root, "data-raw", "output")))
}
