### Author: Zachary G. MacDonald (zmacdona@ucr.edu)
### Claude (Anthropic) was used to standardize and format this script.

### Kinship among the 62 Quino, to identify related individuals before any
### analysis that treats individuals as independent.
###
### Several localities hold two or three individuals collected together, so
### close relatives are plausible. Related individuals are drawn toward each
### other on PC axes and inflate apparent differentiation between localities,
### so they must be identified before the PCA and the clustering are
### interpreted.
###
### Reads the LD-pruned PLINK bed/bim/fam written by the prune and structure
### job on the cluster. Writes a list of individuals to retain, which the PCA
### and any rerun of fastSTRUCTURE should use.

required.pkg <- c("genio",
                  "popkin")
pkgs.not.installed <- required.pkg[!sapply(required.pkg, function(p) require(p, character.only=T))]
if (length(pkgs.not.installed) > 0) install.packages(pkgs.not.installed, dependencies=TRUE)
lapply(required.pkg, library, character.only = TRUE)

### The folder holding the analysis tree that the paths below are relative to.
### Set QUINO_DATA to that folder, or run with it as the working directory.
DATA <- Sys.getenv("QUINO_DATA", ".")
setwd(DATA)

BED_PREFIX <- "Euphydryas/quino/data/quino_pruned"
META_CSV   <- "Euphydryas/Euphydryas_metadata_vcf_order.csv"
ELEV_TSV   <- Sys.getenv("QUINO_ELEV", "Euphydryas/quino/data/quino_elevations.tsv")   ### location_ID and elevation in m; the same values as
   ### inputs/locality_elevations.tsv in this repository
FIG_DIR    <- "Euphydryas/quino/figures"
RES_DIR    <- "Euphydryas/quino/results" 

### The two geographic groups, separated by roughly 75 km with no sampled
### sites between. Used only to set popkin's reference, not as a hypothesis.
COUNTY_SPLIT_LAT <- 33.0

### Kinship thresholds. popkin returns coefficients on the scale where 0.5 is
### self, 0.25 is parent-offspring or full sibs, 0.125 half sibs, 0.0625 first
### cousins. Values are relative to the most distant pair in the sample, so
### they are comparative rather than absolute, and the distribution is
### inspected below before these are relied on.
K_SIB  <- 0.20
K_HALF <- 0.10

stopifnot(file.exists(paste0(BED_PREFIX, ".bed")))


################################################################################
### LOAD GENOTYPES
################################################################################

d <- read_plink(BED_PREFIX)
X <- d$X                                   # loci x individuals, dosages 0/1/2
cat("loaded:", nrow(X), "loci x", ncol(X), "individuals\n")

### popkin tolerates missing data, but dropping loci with any missing call
### keeps this consistent with the PCA, which cannot.
keep <- complete.cases(X)
X <- X[keep, ]
cat("after dropping loci with missing data:", nrow(X), "\n")


################################################################################
### METADATA
################################################################################

meta <- read.csv(META_CSV, stringsAsFactors = FALSE)
idx  <- match(colnames(X), meta$sample)
if (any(is.na(idx))) { cat("UNMATCHED:\n"); print(colnames(X)[is.na(idx)]) }

loc <- meta$location_ID[idx]
lat <- meta$lat[idx]

el <- read.table(ELEV_TSV, sep = "\t", col.names = c("location_ID", "elev"),
                 stringsAsFactors = FALSE)
elev <- el$elev[match(loc, el$location_ID)]

county <- ifelse(lat >= COUNTY_SPLIT_LAT, "Riverside", "San Diego")

cat("\nindividuals:", ncol(X), "from", length(unique(loc)), "localities\n")
cat("per county:", sum(county == "Riverside"), "Riverside,",
    sum(county == "San Diego"), "San Diego\n")
cat("\nlocalities with more than one individual:\n")
print(sort(table(loc)[table(loc) > 1], decreasing = TRUE))


################################################################################
### KINSHIP
###
### popkin estimates kinship without assuming an outbred reference population,
### which matters because methods assuming Hardy-Weinberg in a single panmictic
### population misestimate kinship when structure is present. County is passed
### only to identify the most distant pair, which sets the zero point;
### fastSTRUCTURE returned K = 1, so this choice should have little effect.
################################################################################

kin <- popkin(X, subpops = county, loci_on_cols = FALSE)
rownames(kin) <- colnames(kin) <- colnames(X)

cat("\ninbreeding coefficients (diagonal), highest 10:\n")
print(round(sort(inbr(kin), decreasing = TRUE)[1:10], 4))

ko <- kin; diag(ko) <- NA


################################################################################
### THE DISTRIBUTION, BEFORE ANY THRESHOLD
### In a panmictic sample most pairs sit near zero and relatives appear as a
### separate tail. If the distribution is continuous with no gap, any
### threshold is arbitrary and should be reported as such.
################################################################################

pk <- ko[upper.tri(ko)]
cat("\n=== pairwise kinship, all", length(pk), "pairs ===\n")
print(round(quantile(pk, c(0, 0.5, 0.9, 0.95, 0.99, 0.999, 1)), 4))

cat("\nhighest 20 pairwise values:\n")
print(round(sort(pk, decreasing = TRUE)[1:20], 4))

pdf(file.path(FIG_DIR, "quino_kinship_distribution.pdf"), width = 6, height = 4.5)
par(mar = c(4.5, 4.5, 1.5, 1))
hist(pk, breaks = 80, col = "grey80", border = "grey40",
     main = "", xlab = "pairwise kinship", las = 1)
abline(v = c(K_HALF, K_SIB), col = c("#C57B57", "#8C3B1E"), lwd = 2, lty = 2)
text(K_HALF, par("usr")[4]*0.9, " half sib", col = "#C57B57", adj = 0, cex = 0.8)
text(K_SIB,  par("usr")[4]*0.8, " full sib", col = "#8C3B1E", adj = 0, cex = 0.8)
dev.off()


################################################################################
### WITHIN-SITE VERSUS BETWEEN-SITE KINSHIP
### If sampling within localities captured families, within-site kinship will
### be markedly higher than between-site.
################################################################################

same <- outer(loc, loc, "==")
diag(same) <- NA

cat("\n=== kinship by site relationship ===\n")
cat(sprintf("within site,  n = %5d   mean %.4f   max %.4f\n",
            sum(same, na.rm = TRUE) / 2,
            mean(kin[which(same)], na.rm = TRUE),
            max(kin[which(same)], na.rm = TRUE)))
cat(sprintf("between site, n = %5d   mean %.4f   max %.4f\n",
            sum(!same, na.rm = TRUE) / 2,
            mean(kin[which(!same)], na.rm = TRUE),
            max(kin[which(!same)], na.rm = TRUE)))


################################################################################
### RELATED PAIRS
################################################################################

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
  cat("\n=== pairs with kinship above", K_HALF, "===\n")
  print(rel, row.names = FALSE)
  write.csv(rel, file.path(RES_DIR, "quino_related_pairs.csv"), row.names = FALSE)
} else {
  cat("\nno pairs above kinship", K_HALF, "\n")
  rel <- NULL
}


################################################################################
### PRUNE TO AN UNRELATED SET
### Removing one of each related pair. Where an individual appears in several
### pairs, it is removed first, so the fewest individuals are lost overall.
### Ties are broken by keeping the individual with less missing data.
################################################################################

miss_ind <- colMeans(is.na(d$X))[colnames(X)]

drop <- character(0)
work <- ko
repeat {
  h <- which(work > K_HALF, arr.ind = TRUE)
  h <- h[h[, 1] < h[, 2], , drop = FALSE]
  if (nrow(h) == 0) break
  ### count how many related pairs each individual appears in
  tab <- table(c(rownames(work)[h[, 1]], colnames(work)[h[, 2]]))
  worst <- names(tab)[tab == max(tab)]
  ### among the worst offenders, drop the one with most missing data
  worst <- worst[which.max(miss_ind[worst])]
  drop <- c(drop, worst)
  work[worst, ] <- NA
  work[, worst] <- NA
}

keep_ind <- setdiff(colnames(X), drop)

cat("\n=== pruning to an unrelated set ===\n")
cat("removed:", length(drop), "\n")
if (length(drop)) {
  print(data.frame(sample = drop, site = loc[match(drop, colnames(X))],
                   missing = round(miss_ind[drop], 4)), row.names = FALSE)
}
cat("retained:", length(keep_ind), "individuals from",
    length(unique(loc[match(keep_ind, colnames(X))])), "localities\n")

writeLines(keep_ind, file.path(RES_DIR, "quino_keep_unrelated.txt"))


################################################################################
### FIGURE
################################################################################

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


################################################################################
### DOES KINSHIP EXPLAIN ANYTHING IN THE PCA?
### If the extreme PC scores belong to the most related individuals, those
### axes are tracking relatedness rather than population structure.
################################################################################

pcs_file <- file.path(RES_DIR, "quino_PCA.csv")
if (file.exists(pcs_file)) {
  pcs <- read.csv(pcs_file, stringsAsFactors = FALSE)
  m <- match(colnames(X), pcs$sample)
  maxkin <- apply(ko, 1, max, na.rm = TRUE)

  cat("\n=== PC extremity against maximum kinship to any other individual ===\n")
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
  cat("\nPCA output not found; run the PCA script to enable the comparison\n")
}

cat("\nWrote kinship matrix, figures and keep list to", RES_DIR, "\n")
