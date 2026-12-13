# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# lfmm_diagnostics_and_thresholds.R. Reduces the LFMM2 fits to p-value histograms, thinned QQ points, a table of inflation factors and FDR thresholds on both the controlled and uncontrolled p scales, and a table of significant loci with positions, so figure scripts need not read every locus.
#
# Inputs:  $OUT_DIR/GEA/quino_gea.rds, $OUT_DIR/GEA_riverside/quino_gea.rds, $OUT_DIR/GEA_riverside_k1/quino_gea.rds, $OUT_DIR/GEA_by_predictor/quino_lfmm_by_predictor.rds, $OUT_DIR/GEA_riverside/quino_lfmm_k_sweep.csv (all from gea_rda_lfmm.sh)
# Outputs: $OUT_DIR/supplementary/lfmm_pvalue_histograms.csv, $OUT_DIR/supplementary/lfmm_qq_points.csv, $OUT_DIR/supplementary/lfmm_gif_table.csv, $OUT_DIR/supplementary/lfmm_significant_loci.csv, $OUT_DIR/supplementary/lfmm_diagnostics_summary.txt
# Usage:   Rscript lfmm_diagnostics_and_thresholds.R
#
### The hit lists hold only the significant loci, so a p-value
### histogram or a QQ plot cannot be drawn from them: both need the whole
### distribution, one row per tested locus. This reduces each one to NBIN
### histogram bins and NQQ QQ points.
###
### Raw and controlled p-values. The saved fits hold the p-values after
### genomic control, p_gc = pf(F / gif, d, n - d - 1, lower.tail = FALSE).
### The uncontrolled values are not stored, but they are recoverable exactly,
### because the transform is invertible and gif, d, and n are all recorded:
###     F     = qf(p_gc, d, n - d - 1, lower.tail = FALSE) * gif
###     p_raw = pf(F,    d, n - d - 1, lower.tail = FALSE)
### Both scales are reported. Where p_gc underflows to zero the F statistic
### cannot be recovered, and those loci are counted separately.
###
### The FDR line. A Manhattan plot needs the threshold on the -log10 p scale.
### Benjamini and Hochberg has no fixed critical value, so the line is the
### largest p-value whose adjusted value still clears the rate, which is the
### step-up boundary.
###
### The per-predictor fit is read from GEA_by_predictor, the
### LFMM_BY_PREDICTOR run of gea_rda_lfmm.sh that saved the z-score and
### p-value matrices, so per-predictor histograms, QQ curves, p-values, and
### directions of effect are all produced here. Benjamini and Hochberg values are recomputed from
### the saved p-values; they are a deterministic function of them.
###
### The K sweep records only the inflation factor and hit count per K, so it
### provides no p-value distributions. K = 1 and K = 3 are covered by complete
### fits at those values.

script_dir <- function() {
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else getwd()
}
REPO     <- script_dir()
OUT_DIR  <- Sys.getenv("OUT_DIR",  file.path(REPO, "results"))
OUT      <- file.path(OUT_DIR, "supplementary")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

FDR    <- 0.05
NBIN   <- 100
NQQ    <- 5000
D_ENV  <- 7        ### predictors in the model

### The analyses that hold a full p-value vector. Anything without one cannot
### contribute a histogram or a QQ curve, and is handled separately below.
FITS <- list(
  list(key = "full_joint",      rds = "GEA/quino_gea.rds",
       label = "full 59, joint F test", K = 3,  n = 59),
  list(key = "riverside_k1",    rds = "GEA_riverside_k1/quino_gea.rds",
       label = "Riverside 30, joint F test, chosen K", K = 1, n = 30),
  list(key = "riverside_k3",    rds = "GEA_riverside/quino_gea.rds",
       label = "Riverside 30, joint F test, K carried over", K = 3, n = 30))

hist_rows <- list(); qq_rows <- list(); gif_rows <- list(); summary_lines <- character(0)

bin_counts <- function(p) {
  ### p-values are in [0, 1]; a value of exactly 1 belongs in the last bin
  b <- pmin(as.integer(floor(p * NBIN)) + 1L, NBIN)
  tabulate(b, nbins = NBIN)
}

for (f in FITS) {
  path <- file.path(OUT_DIR, f$rds)
  if (!file.exists(path)) { summary_lines <- c(summary_lines, sprintf("%s: %s absent", f$key, f$rds)); next }
  g <- readRDS(path)
  for (nm in c("lfmm_p", "lfmm_padj", "loci", "gif")) {
    if (is.null(g[[nm]])) stop(f$key, " has no ", nm)
  }
  p_gc <- as.numeric(g$lfmm_p)
  padj <- as.numeric(g$lfmm_padj)
  gif  <- as.numeric(g$gif)[1]
  m    <- length(p_gc)
  df2  <- f$n - D_ENV - 1

  ### recover the uncontrolled p-values, exactly, from the stored ones
  fstat <- qf(p_gc, D_ENV, df2, lower.tail = FALSE) * gif
  p_raw <- pf(fstat, D_ENV, df2, lower.tail = FALSE)
  lost  <- sum(!is.finite(fstat))
  if (lost) summary_lines <- c(summary_lines, sprintf(
    "%s: %d of %d loci had a controlled p-value too small to invert, so their uncontrolled value is not reported",
    f$key, lost, m))

  for (sc in c("controlled", "uncontrolled")) {
    p <- if (sc == "controlled") p_gc else p_raw
    p <- p[is.finite(p)]
    cnt <- bin_counts(p)
    hist_rows[[length(hist_rows) + 1]] <- data.frame(
      analysis = f$key, label = f$label, predictor = "", K = f$K, scale = sc,
      bin = seq_len(NBIN), bin_lower = (seq_len(NBIN) - 1) / NBIN,
      bin_upper = seq_len(NBIN) / NBIN, count = cnt, n_loci = length(p),
      stringsAsFactors = FALSE)

    ### QQ points, thinned evenly in log space over the rank, so the tail that
    ### a QQ plot is read for keeps its resolution while the bulk is summarized
    o <- sort(p, decreasing = FALSE)
    mm <- length(o)
    idx <- unique(round(exp(seq(log(1), log(mm), length.out = min(NQQ, mm)))))
    idx <- idx[idx >= 1 & idx <= mm]
    qq_rows[[length(qq_rows) + 1]] <- data.frame(
      analysis = f$key, label = f$label, predictor = "", K = f$K, scale = sc,
      rank = idx,
      expected_neglog10 = -log10((idx - 0.5) / mm),
      observed_neglog10 = -log10(pmax(o[idx], .Machine$double.xmin)),
      stringsAsFactors = FALSE)
  }

  ### the FDR line, on the scale the plot uses
  pass <- padj < FDR
  thr <- if (any(pass)) max(p_gc[pass]) else NA_real_
  ### The same boundary expressed on the uncontrolled scale, so that a plot of
  ### uncontrolled p-values can carry a line in its own units. Inverting the
  ### control transform is exact, not approximate.
  thr_raw <- if (is.na(thr)) NA_real_ else
    pf(qf(thr, D_ENV, df2, lower.tail = FALSE) * gif, D_ENV, df2, lower.tail = FALSE)
  gif_rows[[length(gif_rows) + 1]] <- data.frame(
    analysis = f$key, label = f$label, predictor = "", K = f$K,
    gif = gif, n_loci_tested = m, n_significant = sum(pass),
    fdr = FDR, p_threshold = thr,
    neglog10_p_threshold = if (is.na(thr)) NA_real_ else -log10(thr),
    p_raw_threshold = thr_raw,
    neglog10_p_raw_threshold = if (is.na(thr_raw)) NA_real_ else -log10(thr_raw),
    distributions_available = TRUE, distribution_in = "", stringsAsFactors = FALSE)
  rm(g, p_gc, padj, fstat, p_raw); gc(full = TRUE)
}

### per predictor
BY_PREDICTOR <- "GEA_by_predictor/quino_lfmm_by_predictor.rds"
by_predictor_padj <- NULL; by_predictor_obj <- NULL
if (file.exists(file.path(OUT_DIR, BY_PREDICTOR))) {
  b <- readRDS(file.path(OUT_DIR, BY_PREDICTOR))
  if (is.null(b$zscores) || is.null(b$pvalues))
    stop(BY_PREDICTOR, " holds no z-score or p-value matrix; run gea_rda_lfmm.sh with ",
         "GEA_RUN=GEA_by_predictor LFMM_BY_PREDICTOR=1")
  preds <- b$predictors
  by_predictor_padj <- t(apply(b$pvalues, 1, p.adjust, method = "BH"))
  for (i in seq_along(preds)) {
    p <- b$pvalues[i, ]
    pa <- by_predictor_padj[i, ]
    cnt <- bin_counts(p)
    hist_rows[[length(hist_rows) + 1]] <- data.frame(
      analysis = "full_per_predictor", label = "full 59, per predictor, z test",
      predictor = preds[i], K = b$K, scale = "controlled",
      bin = seq_len(NBIN), bin_lower = (seq_len(NBIN) - 1) / NBIN,
      bin_upper = seq_len(NBIN) / NBIN, count = cnt, n_loci = length(p),
      stringsAsFactors = FALSE)
    ### the uncontrolled scale, by inverting the per-predictor control
    praw <- pchisq(b$zscores[i, ]^2, df = 1, lower.tail = FALSE)
    hist_rows[[length(hist_rows) + 1]] <- data.frame(
      analysis = "full_per_predictor", label = "full 59, per predictor, z test",
      predictor = preds[i], K = b$K, scale = "uncontrolled",
      bin = seq_len(NBIN), bin_lower = (seq_len(NBIN) - 1) / NBIN,
      bin_upper = seq_len(NBIN) / NBIN, count = bin_counts(praw), n_loci = length(praw),
      stringsAsFactors = FALSE)
    for (sc in c("controlled", "uncontrolled")) {
      v <- if (sc == "controlled") p else praw
      o <- sort(v); mm <- length(o)
      idx <- unique(round(exp(seq(log(1), log(mm), length.out = min(NQQ, mm)))))
      idx <- idx[idx >= 1 & idx <= mm]
      qq_rows[[length(qq_rows) + 1]] <- data.frame(
        analysis = "full_per_predictor", label = "full 59, per predictor, z test",
        predictor = preds[i], K = b$K, scale = sc, rank = idx,
        expected_neglog10 = -log10((idx - 0.5) / mm),
        observed_neglog10 = -log10(pmax(o[idx], .Machine$double.xmin)),
        stringsAsFactors = FALSE)
    }
    pass <- pa < FDR
    thr <- if (any(pass)) max(p[pass]) else NA_real_
    gi <- as.numeric(b$gif)[i]
    thr_raw <- if (is.na(thr)) NA_real_ else
      pchisq(qchisq(thr, df = 1, lower.tail = FALSE) * gi, df = 1, lower.tail = FALSE)
    gif_rows[[length(gif_rows) + 1]] <- data.frame(
      analysis = "full_per_predictor", label = "full 59, per predictor, z test",
      predictor = preds[i], K = b$K, gif = gi,
      n_loci_tested = length(p), n_significant = sum(pass), fdr = FDR,
      p_threshold = thr,
      neglog10_p_threshold = if (is.na(thr)) NA_real_ else -log10(thr),
      p_raw_threshold = thr_raw,
      neglog10_p_raw_threshold = if (is.na(thr_raw)) NA_real_ else -log10(thr_raw),
      distributions_available = TRUE, distribution_in = "", stringsAsFactors = FALSE)
  }
  by_predictor_obj <- b
  summary_lines <- c(summary_lines, sprintf(
    "full_per_predictor: full distributions, p-values, and z-scores read from %s.", BY_PREDICTOR))
} else summary_lines <- c(summary_lines, "full_per_predictor: no per-predictor fit found")

### the K sweep: gif and hit counts only
sw <- file.path(OUT_DIR, "GEA_riverside/quino_lfmm_k_sweep.csv")
if (file.exists(sw)) {
  x <- read.csv(sw)
  ### the sweep was run on the same individuals and loci as the Riverside fit
  ### in the same directory
  n_sweep <- length(readRDS(file.path(OUT_DIR, "GEA_riverside/quino_gea.rds"))$loci)
  for (i in seq_len(nrow(x))) {
    ### distributions_available describes this row, so it is FALSE for every
    ### sweep row: the sweep itself kept no p-values. Where a complete fit at
    ### the same K exists it is named in distribution_in, which is where the
    ### thresholds live.
    gif_rows[[length(gif_rows) + 1]] <- data.frame(
      analysis = sprintf("riverside_sweep_K%d", x$K[i]),
      label = "Riverside 30, K sweep", predictor = "", K = x$K[i],
      gif = x$gif[i], n_loci_tested = n_sweep, n_significant = x$hits[i],
      fdr = FDR, p_threshold = NA_real_, neglog10_p_threshold = NA_real_,
      p_raw_threshold = NA_real_, neglog10_p_raw_threshold = NA_real_,
      distributions_available = FALSE,
      distribution_in = if (x$K[i] == 1) "riverside_k1"
                        else if (x$K[i] == 3) "riverside_k3" else "",
      stringsAsFactors = FALSE)
  }
  summary_lines <- c(summary_lines, paste(
    "riverside_sweep: the sweep kept only gif and hit counts per K. Full distributions",
    "exist for K = 1 and K = 3 because those were fitted as complete runs",
    "(GEA_riverside_k1 and GEA_riverside); no p-values are stored for K = 2, 4, and 5."))
} else summary_lines <- c(summary_lines, "riverside_sweep: quino_lfmm_k_sweep.csv absent")

H <- do.call(rbind, hist_rows); Q <- do.call(rbind, qq_rows); G <- do.call(rbind, gif_rows)
write.csv(H, file.path(OUT, "lfmm_pvalue_histograms.csv"), row.names = FALSE)
write.csv(Q, file.path(OUT, "lfmm_qq_points.csv"), row.names = FALSE)
write.csv(G, file.path(OUT, "lfmm_gif_table.csv"), row.names = FALSE)

### significant loci with positions
rows <- list()
add <- function(analysis, label, K, loci, p, padj, predictor = "") {
  if (!length(loci)) return(invisible(NULL))
  rows[[length(rows) + 1]] <<- data.frame(
    analysis = analysis, label = label, K = K, predictor = predictor,
    locus = loci, chromosome = sub(":.*$", "", loci),
    position = as.numeric(sub("^.*:", "", loci)),
    p = p, p_adjusted = padj, z_sign = NA_integer_, stringsAsFactors = FALSE)
}
for (f in FITS) {
  path <- file.path(OUT_DIR, f$rds)
  if (!file.exists(path)) next
  g <- readRDS(path)
  i <- match(g$lfmm_hits, g$loci)
  add(f$key, f$label, f$K, g$lfmm_hits, g$lfmm_p[i], g$lfmm_padj[i])
  rm(g); gc(full = TRUE)
}
### Per predictor, one row per locus per predictor at which that predictor is
### significant, carrying that predictor's own p, adjusted p, and the sign of
### its z-score so direction can be shown. A locus significant for several
### predictors appears once per predictor, which is what a per-predictor
### Manhattan needs.
if (!is.null(by_predictor_obj)) {
  b <- by_predictor_obj
  for (i in seq_along(b$predictors)) {
    pa <- by_predictor_padj[i, ]
    k <- which(pa < FDR)
    if (!length(k)) next
    lo <- b$loci[k]
    rows[[length(rows) + 1]] <- data.frame(
      analysis = "full_per_predictor", label = "full 59, per predictor, z test",
      K = b$K, predictor = b$predictors[i],
      locus = lo, chromosome = sub(":.*$", "", lo),
      position = as.numeric(sub("^.*:", "", lo)),
      p = b$pvalues[i, k], p_adjusted = pa[k],
      z_sign = as.integer(sign(b$zscores[i, k])), stringsAsFactors = FALSE)
  }
  summary_lines <- c(summary_lines, paste(
    "lfmm_significant_loci.csv: per-predictor rows carry that predictor's own",
    "p-value, its Benjamini and Hochberg value, and the sign of its z-score. A locus",
    "significant for more than one predictor appears once per predictor. Rows for the",
    "joint tests carry the joint p-value and an empty z_sign, the joint test being an",
    "F test with no direction."))
  rm(b); gc(full = TRUE)
}

L <- do.call(rbind, rows)
L <- L[order(L$analysis, L$chromosome, L$position), ]
write.csv(L, file.path(OUT, "lfmm_significant_loci.csv"), row.names = FALSE)
writeLines(summary_lines, file.path(OUT, "lfmm_diagnostics_summary.txt"))

cat(sprintf("\nhistogram rows %d, QQ rows %d, gif rows %d, locus rows %d\n",
            nrow(H), nrow(Q), nrow(G), nrow(L)))
cat("\nFDR", FDR, "thresholds on the -log10 p scale:\n")
for (i in which(G$distributions_available & !is.na(G$neglog10_p_threshold)))
  cat(sprintf("  %-22s K=%d  gif %.3f  %d of %d significant  draw the line at %.4f\n",
              G$analysis[i], G$K[i], G$gif[i], G$n_significant[i],
              G$n_loci_tested[i], G$neglog10_p_threshold[i]))
cat("\nsummary:\n"); for (n in summary_lines) cat(" -", strwrap(n, 76, exdent = 3), sep = "\n   ")
cat("\n\nWrote", OUT, "\n")
