# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# lfmm_thinned_loci_table.R. Draws a shared background of loci, one at random per equal-width genomic bin, and adds every significant locus, for each latent-factor analysis, so a Manhattan plot can show the background cloud without every locus. It writes lfmm_pvalues_thinned.csv, which figure_data_tables.R copies and lfmm_manhattan_figure.R draws from with LFMM_RESOLUTION=thinned.
#
# Inputs:  $OUT_DIR/GEA/quino_gea.rds, $OUT_DIR/GEA_riverside_k1/quino_gea.rds, $OUT_DIR/GEA_by_predictor/quino_lfmm_by_predictor.rds (all from gea_rda_lfmm.sh)
# Outputs: $OUT_DIR/figure_data/lfmm_pvalues_thinned.csv, $OUT_DIR/figure_data/lfmm_thinned_background_settings.tsv
# Usage:   Rscript lfmm_thinned_loci_table.R
#
### A Manhattan plot drawn as a vector figure cannot carry every tested
### locus. It is drawn from a background dense enough to look continuous
### plus every significant locus.
###
### One shared background. The panels are meant to be compared, so every
### analysis reports the same background loci. The background is therefore
### drawn from the loci all analyses tested: the full-59 set and the Riverside
### set differ, because allele frequency and missingness were applied to each
### sample separately, so their intersection is what can be shared. Its size
### is written to lfmm_thinned_background_settings.tsv. Significant loci are added for each
### analysis whether or not they are in the shared background, so thinning
### cannot lose a hit.
###
### Even along the genome. The genome is cut into bins of equal physical width
### and one locus is drawn at random from each occupied bin, so variation in
### SNP density does not show as apparent structure in the cloud. The seed is
### recorded.
###
### Both p scales. The fits store p-values after genomic control. Uncontrolled
### values are given alongside, recovered by inverting the control transform,
### with matching thresholds in lfmm_gif_table.csv
### (lfmm_diagnostics_and_thresholds.R): p goes with neglog10_p_threshold and
### p_raw with neglog10_p_raw_threshold.

script_dir <- function() {
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else getwd()
}
REPO    <- script_dir()
OUT_DIR <- Sys.getenv("OUT_DIR", file.path(REPO, "results"))
OUT     <- file.path(OUT_DIR, "figure_data")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

FDR    <- 0.05
TARGET <- 50000      ### target number of background loci, which sets the bin width
SEED   <- 20261002
D_ENV  <- 7

JOINT <- list(
  list(key = "full_joint",   rds = "GEA/quino_gea.rds",
       label = "full 59, joint F test", K = 3, n = 59),
  list(key = "riverside_k1", rds = "GEA_riverside_k1/quino_gea.rds",
       label = "Riverside 30, joint F test, chosen K", K = 1, n = 30))
BY_PREDICTOR <- "GEA_by_predictor/quino_lfmm_by_predictor.rds"

for (f in c(sapply(JOINT, `[[`, "rds"), BY_PREDICTOR))
  if (!file.exists(file.path(OUT_DIR, f))) stop("missing ", f)

### The shared background
loci_sets <- lapply(JOINT, function(f) readRDS(file.path(OUT_DIR, f$rds))$loci)
by_predictor_loci <- readRDS(file.path(OUT_DIR, BY_PREDICTOR))$loci
### the per-predictor fit uses the same sample and the same filters as the
### joint full-59 fit, so its locus set must be identical; the script stops if
### it is not, since the panels would then not be comparable
if (!identical(by_predictor_loci, loci_sets[[1]]))
  stop("the per-predictor fit does not share the full-59 locus set")

shared <- Reduce(intersect, loci_sets)
cat(sprintf("locus sets: %s\n", paste(sprintf("%s %s", sapply(JOINT, `[[`, "key"),
    format(sapply(loci_sets, length), big.mark = ",")), collapse = ", ")))
cat(sprintf("shared by all: %s\n", format(length(shared), big.mark = ",")))
if (length(shared) < TARGET) stop("only ", length(shared), " shared loci")

chrom <- sub(":.*$", "", shared)
pos   <- as.numeric(sub("^.*:", "", shared))

### bin width from the span actually covered, so the target is met on the
### sequence that exists rather than on the assembly length
span <- sum(tapply(pos, chrom, function(v) diff(range(v))))
width <- max(1, floor(span / TARGET))
key <- paste0(chrom, "_", floor(pos / width))
set.seed(SEED)
### one locus per occupied bin, chosen at random
ord <- sample.int(length(shared))
pick <- ord[!duplicated(key[ord])]
pick <- sort(pick)
cat(sprintf("bin width %s bp over %s bp of sequence, %s background loci drawn under seed %d\n",
            format(width, big.mark = ","), format(span, big.mark = ","),
            format(length(pick), big.mark = ","), SEED))

bg_locus <- shared[pick]
bg_chrom <- chrom[pick]
bg_pos   <- pos[pick]
rm(loci_sets, by_predictor_loci, chrom, pos, key, ord); gc(full = TRUE)

rows <- list()
emit <- function(analysis, label, predictor, K, locus, chr, position,
                 p, p_raw, padj, row_type) {
  rows[[length(rows) + 1]] <<- data.frame(
    analysis = analysis, label = label, predictor = predictor, K = K,
    locus = locus, chromosome = chr, position = position,
    p = p, p_raw = p_raw, p_adjusted = padj,
    significant = padj < FDR, row_type = row_type, stringsAsFactors = FALSE)
}

### The joint tests
for (f in JOINT) {
  g <- readRDS(file.path(OUT_DIR, f$rds))
  df2 <- f$n - D_ENV - 1
  gif <- as.numeric(g$gif)[1]
  praw_of <- function(p) pf(qf(p, D_ENV, df2, lower.tail = FALSE) * gif,
                            D_ENV, df2, lower.tail = FALSE)
  i <- match(bg_locus, g$loci)
  emit(f$key, f$label, "", f$K, bg_locus, bg_chrom, bg_pos,
       g$lfmm_p[i], praw_of(g$lfmm_p[i]), g$lfmm_padj[i], "background")
  ### every hit, whether or not thinning kept it
  h <- match(g$lfmm_hits, g$loci)
  extra <- !(g$lfmm_hits %in% bg_locus)
  if (any(extra)) {
    hh <- h[extra]; lo <- g$lfmm_hits[extra]
    emit(f$key, f$label, "", f$K, lo, sub(":.*$", "", lo),
         as.numeric(sub("^.*:", "", lo)),
         g$lfmm_p[hh], praw_of(g$lfmm_p[hh]), g$lfmm_padj[hh], "hit")
  }
  cat(sprintf("  %-14s %s background, %s hits added (%s of the hits were already in the background)\n",
              f$key, format(length(bg_locus), big.mark = ","),
              format(sum(extra), big.mark = ","),
              format(sum(!extra), big.mark = ",")))
  rm(g); gc(full = TRUE)
}

### The per-predictor tests
b <- readRDS(file.path(OUT_DIR, BY_PREDICTOR))
ib <- match(bg_locus, b$loci)
for (k in seq_along(b$predictors)) {
  pr <- b$predictors[k]
  p  <- b$pvalues[k, ]
  pa <- p.adjust(p, method = "BH")
  z  <- b$zscores[k, ]
  praw <- pchisq(z^2, df = 1, lower.tail = FALSE)
  emit("full_per_predictor", "full 59, per predictor, z test", pr, b$K,
       bg_locus, bg_chrom, bg_pos, p[ib], praw[ib], pa[ib], "background")
  hid <- which(pa < FDR)
  extra <- hid[!(b$loci[hid] %in% bg_locus)]
  if (length(extra)) {
    lo <- b$loci[extra]
    emit("full_per_predictor", "full 59, per predictor, z test", pr, b$K,
         lo, sub(":.*$", "", lo), as.numeric(sub("^.*:", "", lo)),
         p[extra], praw[extra], pa[extra], "hit")
  }
  cat(sprintf("  %-16s %s hits, %s added beyond the background\n",
              pr, format(length(hid), big.mark = ","),
              format(length(extra), big.mark = ",")))
  rm(p, pa, z, praw); gc(full = TRUE)
}
rm(b); gc(full = TRUE)

M <- do.call(rbind, rows)
M <- M[order(M$analysis, M$predictor, M$chromosome, M$position), ]
write.csv(M, file.path(OUT, "lfmm_pvalues_thinned.csv"), row.names = FALSE)

writeLines(c(
  sprintf("background seed\t%d", SEED),
  sprintf("background target per analysis\t%d", TARGET),
  sprintf("background loci drawn\t%d", length(bg_locus)),
  sprintf("bin width bp\t%d", width),
  sprintf("shared locus set size\t%d", length(shared)),
  "background rule\tone locus drawn at random from each occupied bin of equal physical width",
  "shared set rule\tintersection of the locus sets of every analysis reported",
  "hits\tevery locus significant at FDR 0.05 is included for its analysis whether or not thinning kept it"),
  file.path(OUT, "lfmm_thinned_background_settings.tsv"))

cat(sprintf("\n%s rows: %s background, %s hits, across %d analysis-predictor combinations\n",
            format(nrow(M), big.mark = ","),
            format(sum(M$row_type == "background"), big.mark = ","),
            format(sum(M$row_type == "hit"), big.mark = ","),
            nrow(unique(M[, c("analysis", "predictor")]))))
cat(sprintf("significant rows: %s\n", format(sum(M$significant, na.rm = TRUE), big.mark = ",")))
cat("\nWrote", file.path(OUT, "lfmm_pvalues_thinned.csv"), "and lfmm_thinned_background_settings.tsv\n")
