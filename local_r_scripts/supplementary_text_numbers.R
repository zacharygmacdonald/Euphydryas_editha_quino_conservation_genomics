### List of required packages
required.pkg <- c()
if (length(required.pkg)) lapply(required.pkg, library, character.only = TRUE)

### Set wd
### The folder holding the analysis tree that the paths below are relative to.
### Set QUINO_DATA to that folder, or run with it as the working directory.
DATA <- Sys.getenv("QUINO_DATA", ".")
setwd(DATA)

### Numbers the supplementary text needs that are not yet in the manuscript.
### Reads existing outputs only and changes nothing. Everything printed is also
### written to results/quino_supplement_numbers.txt, which is the file to send.
###
###   1  Genome-wide FST and dXY for the two contrasts, from the same pixy
###      window files and filters as the divergence Manhattan script, and also
###      from all windows, so both can be compared with the values in Results.
###   2  Per-chromosome enrichment of LFMM2 hits against between-county FST,
###      as printed by the GEA plot script, and whether the Riverside file exists.
###   3  Which PCA outputs exist in paper_data, since the local PCA summary
###      (969,313 loci, 25 permutations) does not match the PCA in Results.
###   4  The MLPE permutation summary, for Table S7 and the number of permutations.

### Paths
PAPER    <- "Euphydryas/quino/data/paper_data"
RES_DIR  <- "Euphydryas/quino/results"
KEY_CSV  <- file.path(PAPER, "scaffold_key.csv")
OUT_TXT  <- file.path(RES_DIR, "quino_supplement_numbers.txt")

CONTRASTS <- c(county = "Riverside vs San Diego",
               riverside_elev = "High vs low elevation, Riverside")
WINDOWS   <- c("10kb", "20kb")
MIN_SITES <- 1000      ### as in the divergence Manhattan script, for dXY
MIN_SNPS  <- 10        ### as in the divergence Manhattan script, for FST

dir.create(RES_DIR, showWarnings = FALSE, recursive = TRUE)
sink(OUT_TXT, split = TRUE)
cat("QUINO SUPPLEMENT NUMBERS\ngenerated", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n")

have <- function(f) { ok <- file.exists(f); if (!ok) cat("  MISSING:", f, "\n"); ok }


################### 1. Genome-wide FST and dXY ###############################

cat("\n=== 1. GENOME-WIDE FST AND dXY, summed components ===\n")
if (have(KEY_CSV)) {
  key <- read.csv(KEY_CSV, stringsAsFactors = FALSE)
  key <- key[key$analysed %in% c(TRUE, "TRUE"), ]
  for (w in WINDOWS) for (cn in names(CONTRASTS)) {
    f_fst <- file.path(PAPER, sprintf("pixy_%s_%s_fst.csv", cn, w))
    f_dxy <- file.path(PAPER, sprintf("pixy_%s_%s_dxy.csv", cn, w))
    if (!file.exists(f_fst) && !file.exists(f_dxy)) next
    cat(sprintf("\n%s, %s windows\n", CONTRASTS[cn], w))
    if (have(f_fst)) {
      d <- read.csv(f_fst, stringsAsFactors = FALSE)
      d <- d[d$chromosome %in% key$accession, ]
      den <- d$wc_fst_a + d$wc_fst_b + d$wc_fst_c
      keep <- den > 0 & d$no_snps >= MIN_SNPS
      cat(sprintf("  FST all windows        %.5f  (%d windows)\n",
                  sum(d$wc_fst_a, na.rm = TRUE) / sum(den, na.rm = TRUE), nrow(d)))
      cat(sprintf("  FST >= %d SNPs          %.5f  (%d windows)\n", MIN_SNPS,
                  sum(d$wc_fst_a[keep], na.rm = TRUE) / sum(den[keep], na.rm = TRUE),
                  sum(keep, na.rm = TRUE)))
    }
    if (have(f_dxy)) {
      d <- read.csv(f_dxy, stringsAsFactors = FALSE)
      d <- d[d$chromosome %in% key$accession, ]
      keep <- d$count_comparisons > 0 & d$no_sites >= MIN_SITES
      cat(sprintf("  dXY all windows        %.5f  (%d windows)\n",
                  sum(d$count_diffs, na.rm = TRUE) / sum(d$count_comparisons, na.rm = TRUE),
                  nrow(d)))
      cat(sprintf("  dXY >= %d sites       %.5f  (%d windows)\n", MIN_SITES,
                  sum(d$count_diffs[keep], na.rm = TRUE) /
                    sum(d$count_comparisons[keep], na.rm = TRUE), sum(keep, na.rm = TRUE)))
    }
  }
}


################### 2. LFMM2 hits by chromosome ##############################

cat("\n=== 2. LFMM2 HIT ENRICHMENT AGAINST BETWEEN-COUNTY FST, by chromosome ===\n")
enrich <- function(f, label) {
  if (!file.exists(f)) { cat(sprintf("  %s: file not present (%s)\n", label, f)); return(NULL) }
  d <- read.csv(f, stringsAsFactors = FALSE)
  ct <- suppressWarnings(cor.test(d$enrichment, d$county_fst, method = "spearman"))
  cat(sprintf("  %s: %d chromosomes, Spearman rho = %+.3f, p = %.4f\n",
              label, nrow(d), ct$estimate, ct$p.value))
  d
}
ch  <- enrich(file.path(PAPER, "lfmm_hits_by_chromosome.csv"), "all individuals")
chr <- enrich(file.path(PAPER, "lfmm_hits_by_chromosome_riverside.csv"), "Riverside only")
if (!is.null(ch)) {
  top <- ch[order(-ch$county_fst), ][1:3, ]
  cat(sprintf("  three most county-differentiated chromosomes: %.1f%% of hits from %.1f%% of SNPs tested\n",
              100 * sum(top$hits) / sum(ch$hits), 100 * sum(top$tested) / sum(ch$tested)))
  if (!is.null(chr)) {
    topr <- chr[match(top$chromosome, chr$chromosome), ]
    cat(sprintf("  the same chromosomes, Riverside only: %.1f%% of hits from %.1f%% of SNPs tested\n",
                100 * sum(topr$hits, na.rm = TRUE) / sum(chr$hits),
                100 * sum(topr$tested, na.rm = TRUE) / sum(chr$tested)))
  }
}


################### 3. PCA outputs ###########################################

cat("\n=== 3. PCA OUTPUTS PRESENT ===\n")
pca_files <- list.files(c(PAPER, RES_DIR), pattern = "(?i)pca|eigen|PC_", full.names = TRUE)
if (!length(pca_files)) cat("  none found\n")
for (f in pca_files) {
  cat(sprintf("  %s  (%s)\n", f, format(file.info(f)$mtime, "%Y-%m-%d")))
  if (grepl("(?i)eigen|variance", basename(f), perl = TRUE) && grepl("\\.csv$", f)) {
    e <- read.csv(f, stringsAsFactors = FALSE)
    print(head(e, 5), row.names = FALSE)
  }
}


################### 4. MLPE permutation tests #################################

cat("\n=== 4. MLPE PERMUTATION TESTS ===\n")
pf <- file.path(RES_DIR, "quino_MLPE_permutation_summary.csv")
if (have(pf)) print(read.csv(pf, stringsAsFactors = FALSE), row.names = FALSE)

sink()
cat("\nWrote", OUT_TXT, "\n")
