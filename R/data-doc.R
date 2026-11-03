#' Human gene coordinates for hg19/GRCh37
#'
#' A package dataset containing analysis-ready gene coordinates derived from
#' GENCODE v19. The table keeps autosomal genes only and is intended for use as
#' the `gene_info` input in DANDELIONdev2 workflows.
#'
#' `gene_ID` is the recommended column for stable identifier-based matching.
#' The `gene_name` column is provided for readability but is not guaranteed to
#' be unique.
#'
#' Columns:
#' - `Chromosome`: chromosome name with `chr` prefix.
#' - `start`: gene start coordinate stored as integer.
#' - `end`: gene end coordinate stored as integer.
#' - `gene_ID`: Ensembl gene identifier without version suffix.
#' - `gene_name`: gene symbol.
#' - `type`: gene biotype.
#' - `strand`: strand annotation.
#'
#' @format A data frame.
#' @source GENCODE human release 19, comprehensive gene annotation.
#' @name gene_position_hg19
NULL

#' Human gene coordinates for hg38/GRCh38
#'
#' A package dataset containing analysis-ready gene coordinates derived from
#' GENCODE v26. The table keeps autosomal genes only and is intended for use as
#' the `gene_info` input in DANDELIONdev2 workflows.
#'
#' `gene_ID` is the recommended column for stable identifier-based matching.
#' The `gene_name` column is provided for readability but is not guaranteed to
#' be unique.
#'
#' Columns:
#' - `Chromosome`: chromosome name with `chr` prefix.
#' - `start`: gene start coordinate stored as integer.
#' - `end`: gene end coordinate stored as integer.
#' - `gene_ID`: Ensembl gene identifier without version suffix.
#' - `gene_name`: gene symbol.
#' - `type`: gene biotype.
#' - `strand`: strand annotation.
#'
#' @format A data frame.
#' @source GENCODE human release 26, comprehensive gene annotation.
#' @name gene_position_hg38
NULL

#' Toy SNP-mode example dataset
#'
#' A list containing a minimal SNP-mode example used in the package README and
#' tests. It is designed to demonstrate the staged workflow
#' `med_gene() -> calc_pair() -> annotation_snp() -> find_gene_chain()`.
#'
#' Components:
#' - `p_trans`: numeric matrix of distal-to-proximal association p-values.
#' - `p_burden`: burden summary statistics data frame with gene and p-value
#'   columns.
#' - `cis_gene_anno`: SNP-to-cis-gene annotation table used by
#'   `annotation_snp()`.
#' - `snp_info_hg19`: SNP position table with columns `SNP`, `SNPChr`, and
#'   `SNPPos`.
#'
#' @format A named list.
#' @name toy_snp_example
NULL

#' Toy GENE-mode example dataset
#'
#' A list containing a minimal gene-mode example used in the package README and
#' tests. It is designed to demonstrate the staged workflow
#' `med_gene() -> calc_pair() -> annotation_gene() -> find_gene_chain()`.
#'
#' Components:
#' - `p_trans`: numeric matrix of distal-to-proximal association p-values.
#' - `p_burden`: burden summary statistics data frame with gene and p-value
#'   columns.
#'
#' @format A named list.
#' @name toy_gene_example
NULL
