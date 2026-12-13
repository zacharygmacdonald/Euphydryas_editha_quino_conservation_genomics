# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# kinship_and_related_pairs.R. Pairwise kinship among the sequenced Quino
# individuals with popkin, the pairs above the half-sib threshold, and a list
# of individuals that remain after removing one of each related pair.
#
# Inputs:  $PRUNED (LD-pruned PLINK bed/bim/fam), $METADATA (sample,
#          location_ID, and lat), $LAT_CUT, and, if present,
#          $OUT_DIR/tables/quino_PCA.csv (from pca_and_permutation_test.R)
# Outputs: $OUT_DIR/figures/quino_kinship_distribution.pdf,
#          $OUT_DIR/figures/quino_kinship.pdf,
#          $OUT_DIR/tables/quino_related_pairs.csv (only if any pair is
#          related), $OUT_DIR/tables/quino_keep_unrelated.txt, and
#          $OUT_DIR/tables/quino_kinship.csv
# Usage:   Rscript kinship_and_related_pairs.R

### Kinship among the sequenced Quino individuals, to identify related
### individuals before any analysis that treats individuals as independent.
###
### Several localities hold two or three individuals collected together, so
### close relatives are plausible. Related individuals are drawn toward each
### other on PC axes and inflate apparent differentiation between localities,
### so they must be identified before the PCA and the clustering are
### interpreted.
###
### Reads the LD-pruned PLINK bed/bim/fam written by
### biallelic_snp_set_and_ld_pruning.sh. Writes the list of individuals to
### retain; the exclusions it implies are applied when the variant set is built,
### so every later analysis uses the retained individuals.

required.pkg <- c("genio",
                  "popkin")
pkgs.not.installed <- required.pkg[!sapply(required.pkg, function(p) require(p, character.only=T))]
if (length(pkgs.not.installed) > 0) install.packages(pkgs.not.installed, dependencies=TRUE)
lapply(required.pkg, library, character.only = TRUE)

script_dir <- function() {
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else getwd()
}
REPO     <- script_dir()
DATA_DIR <- Sys.getenv("DATA_DIR", file.path(REPO, "data"))
OUT_DIR  <- Sys.getenv("OUT_DIR",  file.path(REPO, "results"))

BED_PREFIX <- Sys.getenv("PRUNED", file.path(DATA_DIR, "quino_snps_ldpruned"))
META_CSV   <- Sys.getenv("METADATA", file.path(DATA_DIR, "sample_metadata.csv"))
FIG_DIR    <- file.path(OUT_DIR, "figures")
RES_DIR    <- file.path(OUT_DIR, "tables")

### County is used only to set popkin's reference, not as a hypothesis. It is
### assigned from the latitude separating Riverside County from San Diego
### County, which is withheld with the coordinates and supplied as the LAT_CUT
### environment variable.
LAT_CUT <- as.numeric(Sys.getenv("LAT_CUT", NA))
if (is.na(LAT_CUT)) stop("set LAT_CUT, the latitude separating the two counties")

### Kinship thresholds. popkin returns coefficients on the scale where 0.5 is
### self, 0.25 is parent-offspring or full sibs, 0.125 half sibs, and 0.0625
### first cousins. Values are relative to the most distant pair in the sample,
### so they are comparative rather than absolute, and the distribution is
### inspected below before these are relied on.
K_SIB  <- 0.20
K_HALF <- 0.10

stopifnot(file.exists(paste0(BED_PREFIX, ".bed")))
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(RES_DIR, showWarnings = FALSE, recursive = TRUE)


### Load genotypes

d <- read_plink(BED_PREFIX)
X <- d$X                                   # loci x individuals, dosages 0/1/2
cat("loaded:", nrow(X), "loci x", ncol(X), "individuals\n")

### popkin tolerates missing data, but dropping loci with any missing call
### keeps this consistent with the PCA, which cannot.
keep <- complete.cases(X)
X <- X[keep, ]
cat("after dropping loci with missing data:", nrow(X), "\n")


### Metadata

meta <- read.csv(META_CSV, stringsAsFactors = FALSE)
idx  <- match(colnames(X), meta$sample)
if (any(is.na(idx))) { cat("UNMATCHED:\n"); print(colnames(X)[is.na(idx)]) }

loc <- meta$location_ID[idx]
lat <- meta$lat[idx]

county <- ifelse(lat >= LAT_CUT, "Riverside", "San Diego")

cat("\nindividuals:", ncol(X), "from", length(unique(loc)), "localities\n")
cat("per county:", sum(county == "Riverside"), "Riverside,",
    sum(county == "San Diego"), "San Diego\n")
cat("\nlocalities with more than one individual:\n")
print(sort(table(loc)[table(loc) > 1], decreasing = TRUE))


### Kinship
###
### popkin estimates kinship without assuming an outbred reference population,
### which matters because methods assuming Hardy-Weinberg in a single panmictic
### population misestimate kinship when structure is present. County is passed
### only to identify the most distant pair, which sets the zero point; where
### structure is weak, this choice has little effect.

kin <- popkin(X, subpops = county, loci_on_cols = FALSE)
rownames(kin) <- colnames(kin) <- colnames(X)

cat("\ninbreeding coefficients (diagonal), highest 10:\n")
print(round(sort(inbr(kin), decreasing = TRUE)[1:10], 4))

ko <- kin; diag(ko) <- NA


### The distribution, before any threshold
### In a panmictic sample most pairs sit near zero and relatives appear as a
### separate tail. If the distribution is continuous with no gap, any
### threshold is arbitrary and should be reported as such.

pk <- ko[upper.tri(ko)]
cat("\npairwise kinship, all", length(pk), "pairs\n")
print(round(quantile(pk, c(0, 0.5, 0.9, 0.95, 0.99, 0.999, 1)), 4))

cat("\nhighest 20 pairwise values:\n")
print(round(sort(pk, decreasing = TRUE)[1:20], 4))

pdf(file.path(FIG_DIR, "quino_kinship_distribution.pdf"), width = 6, height = 4.5)
par(mar = c(4.5, 4.5, 1.5, 1))
hist(pk, breaks = 80, col = "gray80", border = "gray40",
     main = "", xlab = "pairwise kinship", las = 1)
abline(v = c(K_HALF, K_SIB), col = c("#C57B57", "#8C3B1E"), lwd = 2, lty = 2)
text(K_HALF, par("usr")[4]*0.9, " half sib", col = "#C57B57", adj = 0, cex = 0.8)
text(K_SIB,  par("usr")[4]*0.8, " sib / parent-offspring", col = "#8C3B1E", adj = 0, cex = 0.8)
dev.off()


### Within-site versus between-site kinship
### If sampling within localities captured families, within-site kinship will
### be markedly higher than between-site.

same <- outer(loc, loc, "==")
diag(same) <- NA

cat("\nkinship by site relationship\n")
cat(sprintf("within site,  n = %5d   mean %.4f   max %.4f\n",
            sum(same, na.rm = TRUE) / 2,
            mean(kin[which(same)], na.rm = TRUE),
            max(kin[which(same)], na.rm = TRUE)))
cat(sprintf("between site, n = %5d   mean %.4f   max %.4f\n",
            sum(!same, na.rm = TRUE) / 2,
            mean(kin[which(!same)], na.rm = TRUE),
            max(kin[which(!same)], na.rm = TRUE)))


### Related pairs

hits <- which(ko > K_HALF, arr.ind = TRUE)
hits <- hits[hits[, 1] < hits[, 2], , drop = FALSE]

if (nrow(hits) > 0) {
  rel <- data.frame(
    a         = colnames(X)[hits[, 1]],
    site_a    = loc[hits[, 1]],
    b         = colnames(X)[hits[, 2]],
    site_b    = loc[hits[, 2]],
    kinship   = round(ko[hits], 4),
    same_site = loc[hits[, 1]] == loc[hits[, 2]],
    stringsAsFactors = FALSE
  )
  rel$inferred <- ifelse(rel$kinship > K_SIB, "sib / parent-offspring", "half sib")
  rel <- rel[order(-rel$kinship), ]
  cat("\npairs with kinship above", K_HALF, "\n")
  print(rel, row.names = FALSE)
  write.csv(rel, file.path(RES_DIR, "quino_related_pairs.csv"), row.names = FALSE)
} else {
  cat("\nno pairs above kinship", K_HALF, "\n")
}


### Prune to an unrelated set
### One of each related pair is removed. The individual in the most pairs is
### removed first, so that few individuals are lost overall.
### Ties are broken by keeping the individual with less missing data.

miss_ind <- colMeans(is.na(d$X))[colnames(X)]

drop <- character(0)
work <- ko
repeat {
  h <- which(work > K_HALF, arr.ind = TRUE)
  h <- h[h[, 1] < h[, 2], , drop = FALSE]
  if (nrow(h) == 0) break
  tab <- table(c(rownames(work)[h[, 1]], colnames(work)[h[, 2]]))
  worst <- names(tab)[tab == max(tab)]
  ### among the individuals in the most pairs, drop the one with the most
  ### missing data
  worst <- worst[which.max(miss_ind[worst])]
  drop <- c(drop, worst)
  work[worst, ] <- NA
  work[, worst] <- NA
}

keep_ind <- setdiff(colnames(X), drop)

cat("\npruning to an unrelated set\n")
cat("removed:", length(drop), "\n")
if (length(drop)) {
  print(data.frame(sample = drop, site = loc[match(drop, colnames(X))],
                   missing = round(miss_ind[drop], 4)), row.names = FALSE)
}
cat("kept:", length(keep_ind), "individuals from",
    length(unique(loc[match(keep_ind, colnames(X))])), "localities\n")

writeLines(keep_ind, file.path(RES_DIR, "quino_keep_unrelated.txt"))


### Figure

ord <- order(county, loc, colnames(X))

pdf(file.path(FIG_DIR, "quino_kinship.pdf"), width = 9, height = 8)
par(mar = c(5, 5, 2, 5))
plot_popkin(kin[ord, ord],
            labs = loc[ord],
            labs_cex = 0.6,
            labs_las = 2,
            ylab = "")
dev.off()

write.csv(round(kin, 5), file.path(RES_DIR, "quino_kinship.csv"))


### Kinship and PC scores
### If the extreme PC scores belong to the most related individuals, those
### axes are tracking relatedness rather than population structure.

pcs_file <- file.path(RES_DIR, "quino_PCA.csv")
if (file.exists(pcs_file)) {
  pcs <- read.csv(pcs_file, stringsAsFactors = FALSE)
  m <- match(colnames(X), pcs$sample)
  maxkin <- apply(ko, 1, max, na.rm = TRUE)

  cat("\nPC extremity against maximum kinship to any other individual\n")
  cmp <- data.frame(sample = colnames(X), site = loc,
                    PC1 = round(pcs$PC1[m], 1),
                    PC2 = round(pcs$PC2[m], 1),
                    max_kinship = round(maxkin, 4))
  print(head(cmp[order(-abs(cmp$PC1)), ], 12), row.names = FALSE)

  for (j in c("PC1", "PC2", "PC3")) {
    ct <- suppressWarnings(cor.test(abs(pcs[[j]][m]), maxkin))
    cat(sprintf("|%s| vs max kinship:  r = %+.3f  p = %.4f\n",
                j, ct$estimate, ct$p.value))
  }
} else {
  cat("\nPCA output not found; run pca_and_permutation_test.R for the comparison\n")
}

cat("\nWrote the kinship matrix and keep list to", RES_DIR, "and the figures to", FIG_DIR, "\n")
