### Author: Zachary G. MacDonald (zmacdona@ucr.edu)
### Claude (Anthropic) was used to standardize and format this script.

### ============================================================
###  lfmm_all_loci_export.R. Every tested locus for every latent-factor analysis, written
### as parts for the wrapper to concatenate and compress.
### WHY PARTS RATHER THAN ONE OBJECT. Nine analyses over about ten million loci
### each is 89.6 million rows, roughly 8.5 GB before compression. Building that
### as a single table would hold several gigabytes of character vectors in
### memory for no reason, so each analysis is written as it is finished and the
### wrapper joins the parts. No part carries a header; the header is written
### once, separately, so concatenation needs no filtering.
### PRECISION. P-values are written to six significant digits. That is far more
### than a plot can show and enough to recompute a Benjamini and Hochberg
### adjustment, and it roughly halves the file against the 15 to 17 digits
### needed to round-trip a double exactly. Full precision for the significant
### loci is already in lfmm_hits_by_predictor_loci.csv, so nothing is lost that
### is not recoverable there.
### CHROMOSOME AND POSITION are split from the locus identifier once per locus
### set rather than once per analysis. Seven of the nine analyses share the
### full-59 locus set, so splitting per analysis would repeat the same work on
### the same ten million strings seven times.
### THE ADJUSTED VALUES for the per-predictor tests are recomputed here by the
### same Benjamini and Hochberg procedure the fit used, which is exact: they
### are a deterministic function of the stored p-values.
### Usage: lfmm_all_loci_export.R WORKDIR
### ============================================================

suppressPackageStartupMessages(library(data.table))
BASE <- Sys.getenv("BASE", "..")
OUTPUTS   <- file.path(BASE, "outputs")
args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("usage: lfmm_all_loci_export.R WORKDIR")
WORK <- args[1]
dir.create(WORK, showWarnings = FALSE, recursive = TRUE)

FDR   <- 0.05
DIG   <- 6
D_ENV <- 7

COLS <- c("analysis", "predictor", "chromosome", "position", "p", "p_adjusted", "significant")
writeLines(paste(COLS, collapse = ","), file.path(WORK, "header.csv"))

part <- 0L
total <- 0L
put <- function(analysis, predictor, chrom, pos, p, padj) {
  part <<- part + 1L
  dt <- data.table(analysis = analysis, predictor = predictor,
                   chromosome = chrom, position = pos,
                   p = signif(p, DIG), p_adjusted = signif(padj, DIG),
                   significant = padj < FDR)
  f <- file.path(WORK, sprintf("part_%02d.csv", part))
  fwrite(dt, f, col.names = FALSE, quote = FALSE, na = "")
  total <<- total + nrow(dt)
  cat(sprintf("  %-20s %-16s %12s rows, %s significant -> %s\n",
              analysis, if (nzchar(predictor)) predictor else "-",
              format(nrow(dt), big.mark = ","),
              format(sum(dt$significant, na.rm = TRUE), big.mark = ","),
              basename(f)))
  rm(dt); gc(full = TRUE)
}

### ---- the full-59 joint test, and the locus split the predictors reuse ----
g <- readRDS(file.path(OUTPUTS, "GEA/quino_gea.rds"))
full_loci <- g$loci
full_chr  <- sub(":.*$", "", full_loci)
full_pos  <- as.numeric(sub("^.*:", "", full_loci))
put("full_joint", "", full_chr, full_pos, g$lfmm_p, g$lfmm_padj)
rm(g); gc(full = TRUE)

### ---- the seven per-predictor tests ----
b <- readRDS(file.path(OUTPUTS, "GEA_byvar2/quino_lfmm_byvar.rds"))
if (!identical(b$loci, full_loci))
  stop("the per-predictor fit does not share the full-59 locus set")
for (k in seq_along(b$predictors)) {
  p  <- b$pvalues[k, ]
  put("full_per_predictor", b$predictors[k], full_chr, full_pos,
      p, p.adjust(p, method = "BH"))
  rm(p); gc(full = TRUE)
}
rm(b, full_loci, full_chr, full_pos); gc(full = TRUE)

### ---- Riverside at the chosen K ----
r <- readRDS(file.path(OUTPUTS, "GEA_riverside_k1/quino_gea.rds"))
rl <- r$loci
put("riverside_k1", "", sub(":.*$", "", rl), as.numeric(sub("^.*:", "", rl)),
    r$lfmm_p, r$lfmm_padj)
rm(r, rl); gc(full = TRUE)

writeLines(c(sprintf("parts\t%d", part),
             sprintf("rows\t%d", total),
             sprintf("significant_digits\t%d", DIG),
             sprintf("fdr\t%g", FDR),
             "adjusted_values\trecomputed by Benjamini and Hochberg from the stored p-values, identical to the fit",
             "precision_note\tfull precision for significant loci is in lfmm_hits_by_predictor_loci.csv"),
           file.path(WORK, "provenance.tsv"))
cat(sprintf("\n%d parts, %s rows\n", part, format(total, big.mark = ",")))
