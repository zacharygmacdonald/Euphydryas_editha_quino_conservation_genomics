# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# genetic_distance_metric_comparison.R. Compares 1 - IBS with Euclidean and
# Manhattan distances on allele dosages, the proportion of shared alleles, and
# Rousset's a, by Mantel tests between every pair of metrics and between each
# metric and geographic distance, to test whether the choice of metric changes
# the isolation-by-distance result.
#
# Inputs:  $OUT_DIR/landscape/quino_ibd.mdist, quino_ibd.mdist.id, quino_ibd.mibs, and
#          quino_ibd_thin.fam (genetic_distance_ibs.sh), $OUT_DIR/landscape/quino_ibd_thin.traw
#          (dosages of the thinned set, markers by individuals: plink --bfile quino_ibd_thin
#          --allow-extra-chr --recode A-transpose --out quino_ibd_thin),
#          $SNP_PLINK.bim (marker count of the full SNP set), $METADATA (sample coordinates)
# Outputs: $OUT_DIR/landscape/genetic_distance_{one_minus_ibs,euclidean_dosage,proportion_shared_alleles,rousset_a}.csv,
#          $OUT_DIR/landscape/genetic_distance_metric_comparison.csv,
#          $OUT_DIR/landscape/mantel_metric_comparison.csv,
#          $OUT_DIR/landscape/mantel_metric_rank_correlation.csv, $OUT_DIR/landscape/mantel_provenance.tsv
# Usage:   Rscript genetic_distance_metric_comparison.R

### genetic_distance_ibs.sh computed 1 - IBS as the primary distance and wrote
### the IBS matrix and a 500,000 marker thinned fileset beside it so that
### alternative metrics could be compared.
###
### The metrics:
###   1 - IBS, full          the primary matrix, over every SNP in the variant
###                          set (the count is read from $SNP_PLINK.bim and written to
###                          the provenance file), computed by PLINK with
###                          flat-missing
###   1 - IBS, from the IBS  1 minus the IBS matrix from the same PLINK run.
###     matrix               This is an identity check, not a second metric:
###                          it must equal the first exactly, and if it does
###                          not then the two files are not from one run.
###   Euclidean on dosages   on the thinned set, pairwise-complete markers,
###                          divided by the square root of the number of
###                          markers compared
###   Manhattan on dosages   the same, divided by the number compared
###   Rousset's a            on the thinned set, in the form stated below
###   proportion of shared alleles, on the thinned set. This is the IBS
###                          similarity, so 1 - IBS is its complement and the
###                          two carry identical information; it is not an
###                          independent check.
###
### The dosage metrics are normalized by the markers compared. Under the
### per-individual masking of genotype_and_site_filters.sh, call rates differ
### between individuals, so pairs do not share the same number of usable
### markers. An unnormalized sum would make a pair with more usable markers
### look more distant for that reason alone, which is the same artifact
### flat-missing exists to avoid in the PLINK matrix. Normalizing puts every pair on a per-marker footing.
### Rousset's a, in the form used here. Implementations differ, so the formula
### is written out rather than named. With p the within-individual frequency of
### the counted allele, 0, 0.5, or 1:
###   Qij   = p_i p_j + (1 - p_i)(1 - p_j)   identity between the two
###   Qw_i  = 1 if homozygous, 0 if heterozygous   identity within one, drawn
###                                                without replacement
###   a_ij  = (Qw - Qij) / (1 - Qw)   with Qw the mean of Qw_i and Qw_j
### Each term is averaged over the markers a pair shares before the ratio is
### taken, which is the order that keeps the denominator stable.
### What is tested: every pair of metrics against each other, and every metric
### against geographic distance. The second comparison decides whether the
### metric affects the isolation-by-distance result: if the metrics disagree
### with each other but give the same answer against geography, the choice
### does not affect any conclusion drawn here.

suppressPackageStartupMessages({library(vegan); library(data.table)})
script_dir <- function() {
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else getwd()
}
REPO      <- script_dir()
DATA_DIR  <- Sys.getenv("DATA_DIR", file.path(REPO, "data"))
OUT_DIR   <- Sys.getenv("OUT_DIR",  file.path(REPO, "results"))
SNP_PLINK <- Sys.getenv("SNP_PLINK", file.path(DATA_DIR, "quino_snps_filtered"))
METADATA  <- Sys.getenv("METADATA", file.path(DATA_DIR, "sample_metadata.csv"))
LAND      <- file.path(OUT_DIR, "landscape")
OUT       <- LAND
TRAW      <- file.path(LAND, "quino_ibd_thin.traw")
if (!file.exists(TRAW)) stop("missing ", TRAW, "; make it from the thinned set with ",
                             "plink --bfile quino_ibd_thin --allow-extra-chr --recode A-transpose --out quino_ibd_thin")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

NPERM <- 9999
### the full PLINK set the 1 - IBS matrix was computed from, for its marker count
FULL_BIM <- paste0(SNP_PLINK, ".bim")
if (!file.exists(FULL_BIM)) stop("missing ", FULL_BIM, "; set SNP_PLINK")
N_FULL <- as.numeric(strsplit(trimws(system2("wc", c("-l", shQuote(FULL_BIM)), stdout = TRUE)), " +")[[1]][1])
cat(sprintf("markers in the full set: %.0f\n", N_FULL))
SEED  <- 20261005
set.seed(SEED)

### the PLINK matrices

ids <- read.table(file.path(LAND, "quino_ibd.mdist.id"), stringsAsFactors = FALSE)[, 2]
D1 <- as.matrix(read.table(file.path(LAND, "quino_ibd.mdist")))
S  <- as.matrix(read.table(file.path(LAND, "quino_ibd.mibs")))
dimnames(D1) <- dimnames(S) <- list(ids, ids)
n <- length(ids)
cat(sprintf("individuals: %d\n", n))

### 1 - IBS must be exactly 1 minus IBS, or the two files are not one run
D1b <- 1 - S
agree <- max(abs(D1 - D1b))
cat(sprintf("largest difference between the 1-IBS matrix and 1 minus the IBS matrix: %.3e\n", agree))
if (agree > 1e-6) stop("the mdist and mibs files disagree; they are not from one PLINK run")

### dosages on the thinned set

tr <- data.table::fread(TRAW, showProgress = FALSE)
meta_cols <- c("CHR", "SNP", "(C)M", "POS", "COUNTED", "ALT")
gcols <- setdiff(names(tr), meta_cols)
X <- as.matrix(tr[, ..gcols])
### The genotype columns are in .fam order, and PLINK heads them FID_IID.
### With --double-id both halves are the full sample name, so splitting on the
### first underscore mangles names that contain underscores, which these all
### do. Taking the order from the .fam avoids parsing the header at all.
fam <- read.table(file.path(LAND, "quino_ibd_thin.fam"), stringsAsFactors = FALSE)
if (length(gcols) != nrow(fam))
  stop("the dosage file has ", length(gcols), " genotype columns and the fam has ", nrow(fam))
colnames(X) <- fam[[2]]
if (!setequal(colnames(X), ids))
  stop("the thinned fileset and the distance matrix do not hold the same individuals")
X <- X[, ids, drop = FALSE]
cat(sprintf("thinned dosage matrix: %s markers x %d individuals, %.3f%% missing\n",
            format(nrow(X), big.mark = ","), ncol(X), 100 * mean(is.na(X))))
rm(tr); gc(full = TRUE)

het <- X == 1                     # heterozygous
p   <- X / 2                      # within-individual frequency of the counted allele

EUC <- MAN <- ROU <- matrix(0, n, n, dimnames = list(ids, ids))
for (i in seq_len(n - 1)) {
  for (j in (i + 1):n) {
    ok <- !is.na(X[, i]) & !is.na(X[, j])
    m <- sum(ok)
    if (!m) { EUC[i, j] <- MAN[i, j] <- ROU[i, j] <- NA; next }
    d <- X[ok, i] - X[ok, j]
    EUC[i, j] <- sqrt(sum(d * d) / m)
    MAN[i, j] <- sum(abs(d)) / m
    pi_ <- p[ok, i]; pj <- p[ok, j]
    Qij <- mean(pi_ * pj + (1 - pi_) * (1 - pj))
    Qw  <- mean(c(!het[ok, i], !het[ok, j]))
    ROU[i, j] <- if (Qw < 1) (Qw - Qij) / (1 - Qw) else NA
  }
}
sym <- function(M) { M[lower.tri(M)] <- t(M)[lower.tri(M)]; M }
EUC <- sym(EUC); MAN <- sym(MAN); ROU <- sym(ROU)
rm(p, het); gc(full = TRUE)

### 1 - IBS recomputed on the thinned set, to separate the effect of thinning
### from the effect of the metric
IBSt <- matrix(0, n, n, dimnames = list(ids, ids))
for (i in seq_len(n - 1)) for (j in (i + 1):n) {
  ok <- !is.na(X[, i]) & !is.na(X[, j])
  ### IBS as PLINK defines it: the mean over markers of the proportion of
  ### shared alleles, which is 1 - |dosage difference| / 2
  IBSt[i, j] <- 1 - mean(1 - abs(X[ok, i] - X[ok, j]) / 2)
}
IBSt <- sym(IBSt)

### geographic distance

md <- read.csv(METADATA, stringsAsFactors = FALSE)
md <- md[match(ids, md$sample), ]
latc <- if ("lat" %in% names(md)) "lat" else grep("^lat", names(md), value = TRUE)[1]
lonc <- if ("lon" %in% names(md)) "lon" else grep("^lon", names(md), value = TRUE)[1]
la <- md[[latc]]; lo <- md[[lonc]]
stopifnot(!any(is.na(la)), !any(is.na(lo)))
hav <- function(la1, lo1, la2, lo2) {
  R <- 6371.0088; t <- pi / 180
  dla <- (la2 - la1) * t; dlo <- (lo2 - lo1) * t
  a <- sin(dla / 2)^2 + cos(la1 * t) * cos(la2 * t) * sin(dlo / 2)^2
  2 * R * asin(pmin(1, sqrt(a)))
}
GEO <- outer(seq_len(n), seq_len(n), function(i, j) hav(la[i], lo[i], la[j], lo[j]))
dimnames(GEO) <- list(ids, ids)
cat(sprintf("geographic distance: %.1f to %.1f km between individuals\n",
            min(GEO[upper.tri(GEO)]), max(GEO[upper.tri(GEO)])))

### Mantel

### The proportion of shared alleles is the IBS similarity, and 1 - IBS is its
### complement, so the two carry identical information with opposite sign and
### the comparison between them is an identity, not an independent check.
SIM <- 1 - IBSt
diag(SIM) <- 1

### The four metrics, all on the thinned set, written out as matrices
REQ <- list(one_minus_ibs = IBSt, euclidean_dosage = EUC,
            proportion_shared_alleles = SIM, rousset_a = ROU)
REQ_LAB <- c(one_minus_ibs = "1 - identity by state",
             euclidean_dosage = "Euclidean on allele dosages",
             proportion_shared_alleles = "proportion of shared alleles",
             rousset_a = "Rousset a-hat")
for (k in names(REQ)) {
  M <- REQ[[k]]; dimnames(M) <- list(ids, ids)
  write.csv(M, file.path(OUT, sprintf("genetic_distance_%s.csv", k)), quote = FALSE)
}
cat("\nwrote", length(REQ), "matrices, 59 x 59, row and column names are sample IDs\n")

### every pair among the four metrics
qrows <- list()
qn <- names(REQ)
for (i in seq_along(qn)) for (j in seq_along(qn)) if (i < j) {
  for (meth in c("pearson", "spearman")) {
    m <- vegan::mantel(as.dist(REQ[[i]]), as.dist(REQ[[j]]), method = meth,
                       permutations = NPERM, na.rm = TRUE)
    qrows[[length(qrows) + 1]] <- data.frame(
      metric_a = REQ_LAB[[qn[i]]], metric_b = REQ_LAB[[qn[j]]], method = meth,
      mantel_r = m$statistic, p = m$signif, permutations = NPERM,
      pairs = sum(upper.tri(REQ[[i]])),
      note = if ((qn[i] == "one_minus_ibs" && qn[j] == "proportion_shared_alleles") ||
                 (qn[j] == "one_minus_ibs" && qn[i] == "proportion_shared_alleles"))
               "algebraic identity: one is 1 minus the other" else "",
      stringsAsFactors = FALSE)
  }
}
Q <- do.call(rbind, qrows)
write.csv(Q, file.path(OUT, "genetic_distance_metric_comparison.csv"), row.names = FALSE)
cat("\n=== the four metrics, every pair ===\n")
for (k in which(Q$method == "pearson")) {
  sp <- Q[Q$metric_a == Q$metric_a[k] & Q$metric_b == Q$metric_b[k] & Q$method == "spearman", ]
  cat(sprintf("  %-28s vs %-28s Pearson %+.4f (p %.4f)  Spearman %+.4f (p %.4f)%s\n",
              Q$metric_a[k], Q$metric_b[k], Q$mantel_r[k], Q$p[k],
              sp$mantel_r[1], sp$p[1],
              if (nzchar(Q$note[k])) paste0("   <- ", Q$note[k]) else ""))
}

MET <- list("1-IBS, full set" = D1, "1-IBS, thinned" = IBSt,
            "Euclidean on dosages" = EUC, "Manhattan on dosages" = MAN,
            "Rousset a" = ROU)
rows <- list()
add <- function(a, b, A, B) {
  for (meth in c("pearson", "spearman")) {
    m <- vegan::mantel(as.dist(A), as.dist(B), method = meth,
                       permutations = NPERM, na.rm = TRUE)
    rows[[length(rows) + 1]] <<- data.frame(
      matrix_a = a, matrix_b = b, method = meth,
      mantel_r = m$statistic, p = m$signif, permutations = NPERM,
      stringsAsFactors = FALSE)
  }
}
cat("\n=== metric against metric ===\n")
nm <- names(MET)
for (i in seq_along(nm)) for (j in seq_along(nm)) if (i < j) add(nm[i], nm[j], MET[[i]], MET[[j]])
cat("\n=== metric against geographic distance ===\n")
for (i in seq_along(nm)) add(nm[i], "geographic distance, km", MET[[i]], GEO)

R <- do.call(rbind, rows)
write.csv(R, file.path(OUT, "mantel_metric_comparison.csv"), row.names = FALSE)

pr <- function(sub) {
  for (k in which(R$method == "pearson")) {
    if (!sub(R$matrix_b[k])) next
    s <- R[R$matrix_a == R$matrix_a[k] & R$matrix_b == R$matrix_b[k] & R$method == "spearman", ]
    cat(sprintf("  %-22s vs %-24s Pearson r %+.4f (p %.4f)   Spearman %+.4f (p %.4f)\n",
                R$matrix_a[k], R$matrix_b[k], R$mantel_r[k], R$p[k],
                s$mantel_r[1], s$p[1]))
  }
}
cat("\n--- between metrics ---\n");  pr(function(b) b != "geographic distance, km")
cat("\n--- against geography ---\n"); pr(function(b) b == "geographic distance, km")

### the pairwise orderings, which are what a change of metric would alter
U <- sapply(MET, function(M) M[upper.tri(M)])
cat("\nrank correlation between metrics over all", nrow(U), "pairs:\n")
rc <- cor(U, method = "spearman", use = "pairwise.complete.obs")
print(round(rc, 4))
write.csv(as.data.frame(rc), file.path(OUT, "mantel_metric_rank_correlation.csv"))

writeLines(c(sprintf("permutations\t%d", NPERM), sprintf("seed\t%d", SEED),
             sprintf("individuals\t%d", n),
             sprintf("thinned_markers\t%d", nrow(X)),
             sprintf("full_markers\t%.0f", N_FULL),
             sprintf("mdist_vs_1_minus_mibs_max_diff\t%.3e", agree),
             "dosage_metrics\tpairwise-complete markers, normalized per marker compared",
             "rousset_form\t(Qw - Qij)/(1 - Qw), Qw averaged over the two individuals, terms averaged over shared markers before the ratio",
             "geographic_distance\thaversine, km, between individual coordinates"),
           file.path(OUT, "mantel_provenance.tsv"))
cat("\nWrote", file.path(OUT, "mantel_metric_comparison.csv"), "and mantel_metric_rank_correlation.csv\n")
