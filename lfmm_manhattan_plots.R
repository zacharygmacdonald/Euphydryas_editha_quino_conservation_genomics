# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# lfmm_manhattan_plots.R. Draws Manhattan plots of the LFMM2 association tests in R: the full-59 joint test and Riverside at K = 1 in one figure, one panel per predictor in another, and each panel on its own, with the FDR 0.05 line from the diagnostics table.
#
# Inputs:  $OUT_DIR/paper_data/lfmm_pvalues_all.csv.gz (or lfmm_pvalues_thinned.csv with LFMM_RESOLUTION=thinned), $OUT_DIR/paper_data/lfmm_gif_table.csv, $OUT_DIR/paper_data/scaffold_key.csv (all from package_paper_data.R)
# Outputs: $OUT_DIR/figures/LFMM/lfmm_manhattan_<resolution>.png (or .pdf and .jpg), $OUT_DIR/figures/LFMM/lfmm_manhattan_by_predictor_<resolution>.*, $OUT_DIR/figures/LFMM/panels/lfmm_manhattan_<resolution>_<analysis or predictor>.*
# Usage:   LFMM_RESOLUTION=thinned Rscript lfmm_manhattan_plots.R
#
### Packages
### data.table, because the full-resolution table holds every tested locus
### and read.csv is far slower on a table that size.
required.pkg <- c("data.table")
if (length(required.pkg)) lapply(required.pkg, library, character.only = TRUE)

script_dir <- function() {
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else getwd()
}
REPO    <- script_dir()
OUT_DIR <- Sys.getenv("OUT_DIR", file.path(REPO, "results"))

### Where along the genome the environmental associations fall, one panel per
### predictor and one for the joint test.
### Every panel draws every locus in the input table, with nothing sampled,
### dropped, or thinned here. All loci are the same size and shaded by
### chromosome; the dashed line is the p-value at which the false discovery
### rate reaches 0.05 for that test, so the loci called significant are those
### above it. Every predictor is fitted to the same loci.
### p is the genomic-control-adjusted p-value, which is what the fits store and
### what the thresholds are set on, and p_adjusted the Benjamini and Hochberg
### value.
### Two resolutions. The table of every tested locus gives the
### full-resolution figures and needs a raster device and enough memory to
### hold it. The thinned table, a background sample along the genome plus every
### significant locus, gives the same panels from a small file and can be drawn
### as a vector. Set LFMM_RESOLUTION to choose; everything else is identical,
### and output names carry the resolution so the two cannot be confused.

### Settings
PAPER      <- file.path(OUT_DIR, "paper_data")
RESOLUTION <- Sys.getenv("LFMM_RESOLUTION", "all")   # "all" or "thinned"
if (!RESOLUTION %in% c("all", "thinned"))
  stop("LFMM_RESOLUTION must be all or thinned")
PVAL_CSV  <- file.path(PAPER, if (RESOLUTION == "all") "lfmm_pvalues_all.csv.gz"
                              else "lfmm_pvalues_thinned.csv")
GIF_CSV   <- file.path(PAPER, "lfmm_gif_table.csv")
KEY_CSV   <- file.path(PAPER, "scaffold_key.csv")
FIG_DIR   <- file.path(OUT_DIR, "figures", "LFMM")
PANEL_DIR <- file.path(FIG_DIR, "panels")
### Output names carry the resolution, and the device suits the point count.
SUFFIX <- paste0("_", RESOLUTION)

### analyses drawn in the first figure, as named in the file
ANALYSES <- c("full_joint", "riverside_k1")

BAND <- c("grey35", "grey65")     ### alternating chromosomes
LINE <- "#8C3B1E"                 ### the FDR line

PRED_LAB <- c(continentality = "continentality", temp_winter = "winter temp.",
              temp_summer = "summer temp.", precip_winter = "winter precip.",
              precip_summer = "summer precip.", EVI_median = "veg. greenness",
              heatload = "solar heat load")

for (f in c(PVAL_CSV, GIF_CSV, KEY_CSV)) if (!file.exists(f)) stop("missing input: ", f)
dir.create(FIG_DIR,   showWarnings = FALSE, recursive = TRUE)
dir.create(PANEL_DIR, showWarnings = FALSE, recursive = TRUE)

### At full resolution each panel draws every tested locus, so a vector format
### is impractical: a PDF would carry a path object per locus. PNG at 600 dpi
### makes a 13 inch panel 7,800 pixels across, which resolves the point cloud. The
### thinned table is small enough to draw as a vector, so it is written as a
### PDF with a JPEG beside it.
save_fig <- function(path_no_ext, width, height, draw) {
  if (RESOLUTION == "all") {
    png(paste0(path_no_ext, ".png"), width = width, height = height,
        units = "in", res = 600, type = "cairo")
    draw(); dev.off()
  } else {
    pdf(paste0(path_no_ext, ".pdf"), width = width, height = height); draw(); dev.off()
    jpeg(paste0(path_no_ext, ".jpg"), width = width, height = height,
         units = "in", res = 600, quality = 95, type = "cairo")
    draw(); dev.off()
  }
  invisible(path_no_ext)
}

### Text size. Everything is a ratio to the tick labels, so changing CEX_BASE
### moves the whole figure and the proportions hold.
CEX_BASE  <- 1.1
CEX_AXIS  <- CEX_BASE
CEX_LAB   <- CEX_BASE * 1.15
CEX_TITLE <- CEX_BASE * 1.15
CEX_LEG   <- CEX_BASE * 0.95
CEX_TAG   <- CEX_BASE * 1.60
MARF      <- CEX_BASE

### A panel's margins and settings. par("cex") is fixed at 1 because R otherwise
### shrinks it to 0.66 inside a layout with more than two panels.
panel <- function(mar, mgp = c(2.8, 0.7, 0)) {
  par(mar = mar * MARF, mgp = mgp * MARF, cex = 1, bty = "l", las = 1)
}

### Ticks and limits that begin and end on a labeled value, unless rounding
### outward would stretch the axis by more than a tenth of its range.
nice_axis <- function(lim, n = 5, expand = 0.12) {
  lim <- range(lim, finite = TRUE); span <- diff(lim)
  tk <- pretty(lim, n = n); out <- range(tk)
  if (span > 0 && (lim[1] - out[1] > expand * span || out[2] - lim[2] > expand * span)) {
    tk <- tk[tk >= lim[1] & tk <= lim[2]]; out <- lim
  }
  list(ticks = tk, lim = out)
}


### Scaffold order

key <- read.csv(KEY_CSV, stringsAsFactors = FALSE)
key <- key[key$analysed %in% c(TRUE, "TRUE"), ]
key <- key[order(key$rank_by_length), ]
key$offset <- c(0, cumsum(as.numeric(key$length_bp))[-nrow(key)])
key$mid    <- key$offset + key$length_bp / 2
key$band   <- BAND[1 + seq_len(nrow(key)) %% 2]
GENOME <- sum(as.numeric(key$length_bp))


### Load

### fread rather than read.csv, converted to a plain data.frame so that the
### base-R idioms below behave as they would on any data.frame.
pv  <- data.table::fread(PVAL_CSV, showProgress = FALSE)
data.table::setDF(pv)
gif <- read.csv(GIF_CSV,  stringsAsFactors = FALSE)
pv  <- pv[pv$chromosome %in% key$accession, ]
pv$predictor[is.na(pv$predictor)] <- ""

i <- match(pv$chromosome, key$accession)
pv$x    <- key$offset[i] + pv$position
pv$band <- key$band[i]
pv$y    <- -log10(pv$p)
pv$sig  <- pv$significant %in% c(TRUE, "TRUE")

cat("loci per analysis:\n")
print(table(pv$analysis, ifelse(pv$sig, "significant", "background")))

lab_of <- function(a, pred = "") {
  if (nzchar(pred)) return(unname(PRED_LAB[pred]))
  l <- gif$label[match(a, gif$analysis)]
  if (is.na(l)) a else l
}

### the FDR line for an analysis, or for a predictor within it
line_of <- function(a, pred = "") {
  g <- gif$predictor; g[is.na(g)] <- ""
  i <- which(gif$analysis == a & g == pred)
  if (!length(i)) NA_real_ else gif$neglog10_p_threshold[i[1]]
}


### Panels

manhattan <- function(a, pred = "", show_chr = TRUE, title = NULL,
                      mar = NULL) {
  d <- pv[pv$analysis == a & pv$predictor == pred, ]
  if (!nrow(d)) { plot.new(); text(0.5, 0.5, paste("nothing for", a, pred)); return(invisible()) }
  n_sig_all <- sum(d$sig)
  ax <- nice_axis(range(d$y, na.rm = TRUE))
  
  panel(if (is.null(mar)) c(if (show_chr) 4.2 else 2.0, 5.4, 2.4, 1.2) else mar)
  plot(NA, xlim = c(0, GENOME), ylim = ax$lim, xaxt = "n", yaxt = "n",
       xlab = "", ylab = expression(-log[10]*italic(p)), cex.lab = CEX_LAB)
  axis(2, at = ax$ticks, las = 1, cex.axis = CEX_AXIS)
  
  points(d$x, d$y, pch = 16, cex = 0.35, col = adjustcolor(d$band, 0.75))
  
  th <- line_of(a, pred)
  if (!is.na(th)) abline(h = th, lty = 2, lwd = 1.8, col = LINE)
  
  if (show_chr) {
    lab <- seq_len(nrow(key)) %% 2 == 1
    axis(1, at = key$mid[lab], labels = sub("^chr", "", key$chr_label[lab]),
         tick = FALSE, cex.axis = CEX_AXIS * 0.85, line = -0.4 * MARF)
    mtext("Chromosome", side = 1, line = 2.6 * MARF, cex = CEX_LAB)
  }
  ttl <- if (!is.null(title)) title else lab_of(a, pred)
  ### the title counts significant loci; both tables hold every significant locus
  mtext(sprintf("%s, %s significant", ttl,
                format(n_sig_all, big.mark = ",")),
        side = 3, line = 0.4 * MARF, adj = 0, cex = CEX_TITLE)
}

### predictors present in the file, commonest first
PREDS <- names(sort(tapply(pv$sig[pv$predictor != ""],
                           pv$predictor[pv$predictor != ""], sum),
                    decreasing = TRUE))
cat("predictors:", paste(PRED_LAB[PREDS], collapse = ", "), "\n")


### The figures

### the joint test and the Riverside run
save_fig(file.path(FIG_DIR, paste0("lfmm_manhattan", SUFFIX)), 13, 7.2, function() {
  layout(matrix(1:2, ncol = 1), heights = c(1, 1.18))
  manhattan(ANALYSES[1], show_chr = FALSE)
  manhattan(ANALYSES[2])
  layout(1)
})

### one panel per predictor, every panel over the same loci
save_fig(file.path(FIG_DIR, paste0("lfmm_manhattan_by_predictor", SUFFIX)), 13,
         1.9 * length(PREDS) + 1.1, function() {
           layout(matrix(seq_along(PREDS), ncol = 1),
                  heights = c(rep(1, length(PREDS) - 1), 1.35))
           for (k in seq_along(PREDS))
             manhattan("full_per_predictor", pred = PREDS[k],
                       show_chr = k == length(PREDS))
           layout(1)
         })

### the same panels, each as its own file
for (a in ANALYSES) local({
  an <- a
  save_fig(file.path(PANEL_DIR, paste0("lfmm_manhattan", SUFFIX, "_", an)), 11, 4.4,
           function() manhattan(an))
})
for (p in PREDS) local({
  pp <- p
  save_fig(file.path(PANEL_DIR, paste0("lfmm_manhattan", SUFFIX, "_", pp)), 11, 4.4,
           function() manhattan("full_per_predictor", pred = pp))
})


### Numbers behind the figures

cat("\n=== significant loci and the FDR line ===\n")
for (a in ANALYSES)
  cat(sprintf("%-18s %7s significant, line at %.2f\n", lab_of(a),
              format(sum(pv$analysis == a & pv$sig), big.mark = ","), line_of(a)))
for (p in PREDS)
  cat(sprintf("  %-16s %7s significant, line at %.2f\n", PRED_LAB[p],
              format(sum(pv$predictor == p & pv$sig), big.mark = ","),
              line_of("full_per_predictor", p)))

cat("\nWrote figures to", FIG_DIR, "\n")