# Read PLINK recode12 output, retaining FID/IID as text (including leading zeros).
.read_plink_ped <- function(f_ped, f_map) {
  map <- utils::read.table(f_map, stringsAsFactors = FALSE)
  ped <- utils::read.table(f_ped, colClasses = "character", stringsAsFactors = FALSE)
  if (ncol(ped) != 6L + 2L * nrow(map)) stop("PED/MAP dimensions do not agree.")
  W <- matrix(NA_real_, nrow(ped), nrow(map))
  for (j in seq_len(nrow(map))) {
    a <- as.integer(ped[[6 + 2 * j - 1]])
    b <- as.integer(ped[[6 + 2 * j]])
    if (anyNA(c(a, b)) || any(!c(a, b) %in% 0:2)) stop("Expected PLINK recode12 alleles 0,1,2.")
    alleles <- unique(c(a, b))
    alleles <- alleles[alleles != 0]
    if (!length(alleles)) next
    W[, j] <- (a != alleles[1]) + (b != alleles[1])
    W[a == 0 | b == 0, j] <- NA_real_
  }
  list(W = W, fam = ped[, 1:6, drop = FALSE], map = map)
}

.normalize_genotypes <- function(W) {
  means <- colMeans(W, na.rm = TRUE)
  centered <- sweep(W, 2, means, "-")
  centered[is.na(centered)] <- 0
  variances <- apply(centered, 2, stats::var)
  scaled <- sweep(centered, 2, sqrt(variances), "/")
  scaled[!is.finite(scaled)] <- 0
  scaled
}
