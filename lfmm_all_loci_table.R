# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# lfmm_all_loci_table.R. Writes every tested locus for every latent-factor
# analysis (the full-59 joint test, the seven per-predictor tests, and
# Riverside at K = 1) to one compressed table, lfmm_pvalues_all.csv.gz, with
# chromosome, position, p, Benjamini and Hochberg adjusted p, and a
# significance flag. figure_data_tables.R copies it and lfmm_manhattan_figure.R
# draws from it.
#
# Inputs:  $OUT_DIR/GEA/quino_gea.rds,
#          $OUT_DIR/GEA_by_predictor/quino_lfmm_by_predictor.rds, and
#          $OUT_DIR/GEA_riverside_k1/quino_gea.rds (all from gea_rda_lfmm.sh)
# Outputs: $OUT_DIR/figure_data/lfmm_pvalues_all.csv.gz and
#          $OUT_DIR/figure_data/lfmm_pvalues_all_settings.tsv
# Usage:   Rscript lfmm_all_loci_table.R

### The analyses are the full-59 joint test, the per-predictor tests (the
### LFMM_BY_PREDICTOR=1 run in $OUT_DIR/GEA_by_predictor, which stores the
### p-value matrix), and Riverside at K = 1. The script prints the row count
### and writes it to the settings file.
###
### Written in parts. Building the whole table in memory would hold several
### gigabytes of character vectors, so each analysis is written to a part file
### as it is finished. The parts carry no header; the header is
### written once, and the parts are concatenated and compressed with gzip. The
### parts go to a temporary directory under R's tempdir(), which follows
### TMPDIR, and are removed at the end.
###
### Precision. P-values are written to six significant digits, which is enough
### to recompute a Benjamini and Hochberg adjustment and roughly halves the
### file against the 15 to 17 digits needed to round-trip a double exactly.
###
### Chromosome and position are split from the locus identifier once per locus
### set, since the joint and per-predictor tests share the full-59 locus set.
###
### The adjusted values for the per-predictor tests are recomputed here by the
### Benjamini and Hochberg procedure the fit used; they are a deterministic
### function of the stored p-values.
###
### Failure. The row count and header of the compressed file are checked
### against what was written, and the file is moved into place only after both
### checks pass, so a failure cannot leave a truncated file where a good one was.

suppressPackageStartupMessages(library(data.table))
script_dir <- function() {
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else getwd()
}
REPO    <- script_dir()
OUT_DIR <- Sys.getenv("OUT_DIR", file.path(REPO, "results"))
OUT <- file.path(OUT_DIR, "figure_data")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
DEST <- file.path(OUT, "lfmm_pvalues_all.csv.gz")

### the fits read
FULL_RDS  <- file.path(OUT_DIR, "GEA/quino_gea.rds")
BY_PREDICTOR_RDS <- file.path(OUT_DIR, "GEA_by_predictor/quino_lfmm_by_predictor.rds")
RIV_RDS   <- file.path(OUT_DIR, "GEA_riverside_k1/quino_gea.rds")
for (f in c(FULL_RDS, BY_PREDICTOR_RDS, RIV_RDS)) if (!file.exists(f)) stop("missing input: ", f)

FDR <- 0.05
DIG <- 6

tmp_root <- tempdir()
WORK <- file.path(tmp_root, paste0("lfmm_all_", Sys.getpid()))
dir.create(WORK, showWarnings = FALSE, recursive = TRUE)
on.exit(unlink(WORK, recursive = TRUE), add = TRUE)

COLS <- c("analysis", "predictor", "chromosome", "position", "p", "p_adjusted", "significant")
HEADER <- paste(COLS, collapse = ",")
writeLines(HEADER, file.path(WORK, "header.csv"))

part <- 0L
total <- 0
put <- function(analysis, predictor, chrom, pos, p, padj) {
  part <<- part + 1L
  dt <- data.table(analysis = analysis, predictor = predictor,
                   chromosome = chrom, position = pos,
                   p = signif(p, DIG), p_adjusted = signif(padj, DIG),
                   significant = padj < FDR)
  f <- file.path(WORK, sprintf("part_%02d.csv", part))
  fwrite(dt, f, col.names = FALSE, quote = FALSE, na = "")
  total <<- total + nrow(dt)
  cat(sprintf("  %-20s %-16s %12s rows, %s significant\n",
              analysis, if (nzchar(predictor)) predictor else "-",
              format(nrow(dt), big.mark = ","),
              format(sum(dt$significant, na.rm = TRUE), big.mark = ",")))
  rm(dt); gc(full = TRUE)
}

### The full-59 joint test, and the locus split the predictors reuse
g <- readRDS(FULL_RDS)
full_loci <- g$loci
full_chr  <- sub(":.*$", "", full_loci)
full_pos  <- as.numeric(sub("^.*:", "", full_loci))
put("full_joint", "", full_chr, full_pos, g$lfmm_p, g$lfmm_padj)
rm(g); gc(full = TRUE)

### The per-predictor tests
b <- readRDS(BY_PREDICTOR_RDS)
if (is.null(b$pvalues)) stop(BY_PREDICTOR_RDS, " holds no p-value matrix")
if (!identical(b$loci, full_loci))
  stop("the per-predictor fit does not share the full-59 locus set")
for (k in seq_along(b$predictors)) {
  p <- b$pvalues[k, ]
  put("full_per_predictor", b$predictors[k], full_chr, full_pos,
      p, p.adjust(p, method = "BH"))
  rm(p); gc(full = TRUE)
}
n_pred <- length(b$predictors)
rm(b, full_loci, full_chr, full_pos); gc(full = TRUE)

### Riverside at the chosen K
r <- readRDS(RIV_RDS)
rl <- r$loci
put("riverside_k1", "", sub(":.*$", "", rl), as.numeric(sub("^.*:", "", rl)),
    r$lfmm_p, r$lfmm_padj)
rm(r, rl); gc(full = TRUE)

### Concatenate, compress, and check
cat("\nconcatenating and compressing\n")
gz <- file.path(WORK, "out.csv.gz")
parts <- sprintf("part_%02d.csv", seq_len(part))
cmd <- sprintf("cd %s && cat header.csv %s | gzip -6 > %s",
               shQuote(WORK), paste(parts, collapse = " "), shQuote(gz))
if (system(cmd) != 0) stop("compression failed; nothing written")

### one decompression pass reports both the row count and the header
st <- system(sprintf("zcat %s | awk 'NR == 1 { h = $0 } END { printf \"%%d\\t%%s\", NR - 1, h }'",
                     shQuote(gz)), intern = TRUE)
got <- as.numeric(sub("\t.*$", "", st)); hdr <- sub("^[^\t]*\t", "", st)
cat(sprintf("rows written %s, rows in the compressed file %s\n",
            format(total, big.mark = ","), format(got, big.mark = ",")))
if (got != total) stop("row count does not match; nothing written")
if (hdr != HEADER) stop("unexpected header: ", hdr, "; nothing written")

if (!file.copy(gz, paste0(DEST, ".tmp"), overwrite = TRUE) ||
    !file.rename(paste0(DEST, ".tmp"), DEST)) stop("could not write ", DEST)
writeLines(c(sprintf("parts\t%d", part),
             sprintf("rows\t%.0f", total),
             sprintf("per_predictor_fit\t%s", basename(dirname(BY_PREDICTOR_RDS))),
             sprintf("predictors\t%d", n_pred),
             sprintf("significant_digits\t%d", DIG),
             sprintf("fdr\t%g", FDR),
             "adjusted_values\trecomputed by Benjamini and Hochberg from the stored p-values"),
           file.path(OUT, "lfmm_pvalues_all_settings.tsv"))
cat("\nWrote", DEST, "\n")
