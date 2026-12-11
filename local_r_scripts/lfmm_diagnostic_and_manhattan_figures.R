### List of required packages
required.pkg <- c()
if (length(required.pkg)) lapply(required.pkg, library, character.only = TRUE)

### Set wd
### The folder holding the analysis tree that the paths below are relative to.
### Set QUINO_DATA to that folder, or run with it as the working directory.
DATA <- Sys.getenv("QUINO_DATA", ".")
setwd(DATA)

### Two sets of figures from the LFMM2 genotype-environment association results:
### diagnostics of calibration, and Manhattan plots of where associations fall.
###
### DIAGNOSTICS
### Whether the latent factors control population structure, which is the
### question a reader should ask of any genotype-environment association before
### reading its hits.
###
### A test that is correctly calibrated under the null returns p-values that are
### uniform between 0 and 1, apart from an excess near zero contributed by the
### loci that genuinely associate. Structure that the model has not absorbed
### inflates the whole distribution instead, piling p-values toward zero across
### the board, and the genomic inflation factor measures that pile-up as the
### ratio of the median observed test statistic to its expectation. One is
### perfect calibration, and values above one mean residual structure, weak
### signal spread across many loci, or both.
###
###   a  P-value histograms. Flat with a spike at zero is what a controlled test
###      looks like; a ramp rising toward zero is inflation.
###   b  Quantile-quantile plots on the -log10 scale. The diagonal is the null;
###      a curve lifting off it along its whole length is inflation, while a
###      tail departing only at the top is signal.
###   c  The inflation factor across latent factors for the Riverside analysis.
###      It rises with K rather than falling, which is the reverse of the usual
###      behaviour and is why K was chosen as the value nearest one.
###
### MANHATTAN PLOTS
### Where along the genome the environmental associations fall, one panel per
### predictor and one for the joint test.
###
### Every panel draws every locus in the input file, with nothing sampled,
### dropped or thinned here. All loci are the same size and shaded by
### chromosome; the dashed line is the p-value at which the false discovery rate
### reaches 0.05 for that test, so the loci called significant are those above
### it. The predictors differ only in their results, not in what was tested:
### each was fitted to the same 9,849,361 loci.
###
### p is the genomic-control-adjusted p-value, which is what the fits store and
### what the thresholds are set on. p_raw is the uncontrolled value and
### p_adjusted the Benjamini and Hochberg value, both kept in the input for
### reference.

### Paths
PAPER     <- "Euphydryas/quino/data/paper_data"
HIST_CSV  <- file.path(PAPER, "lfmm_pvalue_histograms.csv")
QQ_CSV    <- file.path(PAPER, "lfmm_qq_points.csv")
GIF_CSV   <- file.path(PAPER, "lfmm_gif_table.csv")
PVAL_CSV  <- file.path(PAPER, "lfmm_pvalues_thinned.csv")
KEY_CSV   <- file.path(PAPER, "scaffold_key.csv")
FIG_DIR   <- "Euphydryas/quino/figures/LFMM"
PANEL_DIR <- file.path(FIG_DIR, "panels")

SCALE  <- "controlled"    ### "controlled" or "raw", which p-values to draw
COLS   <- c("#8C3B1E", "#2C6FA8", "#6E8B3D", "#7D6B8C")

### analyses drawn in the first Manhattan figure, as named in the file
MANH_ANALYSES <- c("full_joint", "riverside_k1")

BAND <- c("grey35", "grey65")     ### alternating chromosomes
LINE <- "#8C3B1E"                 ### the FDR line

PRED_LAB <- c(continentality = "seasonality", temp_winter = "winter temp.",
              temp_summer = "summer temp.", precip_winter = "winter precip.",
              precip_summer = "summer precip.", EVI_median = "veg. greenness",
              heatload = "solar heat load")

for (f in c(HIST_CSV, QQ_CSV, GIF_CSV, PVAL_CSV, KEY_CSV)) if (!file.exists(f)) stop("missing input: ", f)
dir.create(FIG_DIR,   showWarnings = FALSE, recursive = TRUE)
dir.create(PANEL_DIR, showWarnings = FALSE, recursive = TRUE)

### Every figure is written twice, as a PDF for the manuscript and a JPEG for
### slides and email, drawn by the same code so the two cannot drift apart.
save_fig <- function(path_no_ext, width, height, draw) {
  pdf(paste0(path_no_ext, ".pdf"), width = width, height = height)
  draw(); dev.off()
  jpeg(paste0(path_no_ext, ".jpg"), width = width, height = height,
       units = "in", res = 300, quality = 95)
  draw(); dev.off()
  invisible(path_no_ext)
}

### Text size. Everything is a ratio to the tick labels, so changing CEX_BASE
### moves the whole figure and the proportions hold.
CEX_BASE  <- 1.1
CEX_AXIS  <- CEX_BASE           ### tick labels
CEX_LAB   <- CEX_BASE * 1.15    ### axis titles
CEX_TITLE <- CEX_BASE * 1.15    ### panel titles
CEX_LEG   <- CEX_BASE * 0.95    ### legends
CEX_TAG   <- CEX_BASE * 1.60    ### panel letters

### Margins and label positions are measured in lines of text, so they have to
### grow with the type or labels run off the page.
MARF <- CEX_BASE

### A panel's margins and settings. par("cex") is fixed at 1 because R otherwise
### shrinks it to 0.66 inside a layout with more than two panels, so a combined
### figure would not match the standalone panels.
panel <- function(mar = c(4.6, 5.4, 2.4, 1.2), mgp = c(2.8, 0.7, 0)) {
  par(mar = mar * MARF, mgp = mgp * MARF, cex = 1, bty = "l", las = 1)
}

### Ticks and limits that begin and end on a labelled value, but only where
### rounding outward costs less than a tenth of the range; otherwise the limits
### follow the data and the ticks sit inside them.
nice_axis <- function(lim, n = 5, expand = 0.12) {
  lim <- range(lim, finite = TRUE); span <- diff(lim)
  tk <- pretty(lim, n = n); out <- range(tk)
  if (span > 0 && (lim[1] - out[1] > expand * span || out[2] - lim[2] > expand * span)) {
    tk <- tk[tk >= lim[1] & tk <= lim[2]]; out <- lim
  }
  list(ticks = tk, lim = out)
}
axis_y <- function(ax, cex = CEX_AXIS, side = 2)
  axis(side, at = ax$ticks, las = 1, cex.axis = cex)

### a panel letter in the margin, where it cannot land on a legend
panel_tag <- function(tag, cex = CEX_TAG)
  mtext(tag, side = 3, line = 0.4 * MARF, adj = 0, cex = cex)



### Margins per panel, in lines. Panel c needs a wide right margin for its
### second axis; a and b do not. The inner plot is held at the same width in
### inches regardless, see the layout below.
MAR_AB <- c(4.6, 5.4, 2.4, 1.2)
MAR_C  <- c(4.6, 5.4, 2.4, 5.6)
PLOT_W <- 3.6    ### inches, the x axis of every panel
PLOT_H <- 4.2    ### inches, the y axis of every panel


################### Load ######################################################

hs  <- read.csv(HIST_CSV, stringsAsFactors = FALSE)
qq  <- read.csv(QQ_CSV,   stringsAsFactors = FALSE)
gif <- read.csv(GIF_CSV,  stringsAsFactors = FALSE)

hs <- hs[hs$scale == SCALE, ]
qq <- qq[qq$scale == SCALE, ]

### The per-predictor analysis holds seven distributions, one per predictor,
### under a single analysis name. Drawn as one curve, its histogram stacks the
### seven (density near 7) and its QQ line zigzags between them, so it is left
### out of the diagnostics; its inflation factors are in the GIF table.
hs <- hs[hs$analysis != "full_per_predictor", ]
qq <- qq[qq$analysis != "full_per_predictor", ]

### only the analyses that kept a p-value vector can be drawn; the others are
### in the inflation table alone, which is what panel c uses
ANALYSES <- unique(hs$analysis)
cat("analyses with distributions on disk:", paste(ANALYSES, collapse = ", "), "\n")
### short labels, since the packaged ones run to several words and a legend of
### those sits on top of the curves
lab_of <- function(a) {
  short <- c(full_joint = "all 59", riverside_k1 = "Riverside, K = 1",
             riverside_k3 = "Riverside, K = 3")
  out <- unname(short[a])
  l <- gif$label[match(a, gif$analysis)]
  ifelse(is.na(out), ifelse(is.na(l), a, l), out)
}
gif_of <- function(a) gif$gif[match(a, gif$analysis)]
COL <- setNames(COLS[seq_along(ANALYSES)], ANALYSES)



################### Panels ####################################################

### Legend corner that no drawn line passes through. Tries the original
### bottom-right first, then the other corners and edges, testing every plotted
### point against the legend's box; the first clear position is used.
clear_corner <- function(xs, ys, ...) {
  ok <- is.finite(xs) & is.finite(ys); xs <- xs[ok]; ys <- ys[ok]
  for (pos in c("bottomright", "topright", "topleft", "bottomleft",
                "right", "top", "bottom", "left")) {
    r <- legend(pos, plot = FALSE, ...)$rect
    if (!any(xs >= r$left & xs <= r$left + r$w & ys <= r$top & ys >= r$top - r$h))
      return(pos)
  }
  "bottomright"
}

### histograms are drawn as step outlines rather than bars, so several analyses
### can be compared in one panel without one hiding another
panel_hist <- function(cex_lab = CEX_LAB, cex_axis = CEX_AXIS) {
  ### R shrinks par("cex") to 0.66 inside a multi-panel layout, so every size
  ### set below would be multiplied by that in the combined figure and not in
  ### the standalone panels. Fixing it at 1 makes the sizes mean what they say.
  panel(MAR_AB, c(2.8, 0.7, 0))
  d0 <- hs[hs$analysis == ANALYSES[1], ]
  d0 <- d0[order(d0$bin), ]
  ### counts as a density, so analyses testing different numbers of loci are
  ### comparable: a flat null sits at 1 whatever the number of loci
  dens <- function(d) d$count / d$n_loci * nrow(d)
  ymax <- max(sapply(ANALYSES, function(a) max(dens(hs[hs$analysis == a, ]))))
  plot(NA, xlim = c(0, 1), ylim = c(0, min(ymax, 8)), las = 1, bty = "l",
       xlab = "p-value", ylab = "Density", cex.lab = cex_lab, cex.axis = cex_axis)
  abline(h = 1, lty = 2, col = "grey55")
  for (a in ANALYSES) {
    d <- hs[hs$analysis == a, ]; d <- d[order(d$bin), ]
    lines(c(d$bin_lower, 1), c(dens(d), dens(d)[nrow(d)]), type = "s",
          lwd = 2.2, col = COL[a])
  }
  ### every drawn step, for placing the legend clear of the lines; values
  ### above the axis limit are off the plot and do not count
  hx <- unlist(lapply(ANALYSES, function(a) hs$bin_lower[hs$analysis == a]))
  hy <- unlist(lapply(ANALYSES, function(a) dens(hs[hs$analysis == a, ])))
  hy[hy > par("usr")[4]] <- NA
  leg_args <- list(bty = "n", lwd = 2.2, col = COL[ANALYSES], cex = cex_axis,
                   legend = sprintf("%s, GIF = %.2f", lab_of(ANALYSES), gif_of(ANALYSES)))
  do.call(legend, c(list(do.call(clear_corner, c(list(hx, hy), leg_args))), leg_args))
}

panel_qq <- function(cex_lab = CEX_LAB, cex_axis = CEX_AXIS) {
  panel(MAR_AB, c(2.8, 0.7, 0))
  qq <- qq[qq$expected_neglog10 >= 0, ]
  ax <- nice_axis(c(0, max(qq$expected_neglog10)))
  ay <- nice_axis(c(0, quantile(qq$observed_neglog10, 0.999)))
  lim <- ax$lim; ylm <- ay$lim
  ### no asp = 1 here: the observed range is several times the expected range,
  ### so forcing equal units expands the x axis into negative values
  plot(NA, xlim = lim, ylim = ylm, las = 1, bty = "l",
       xlab = expression("Expected "*-log[10]*italic(p)),
       ylab = expression("Observed "*-log[10]*italic(p)),
       cex.lab = cex_lab, cex.axis = cex_axis)
  abline(0, 1, lty = 2, col = "grey55")
  for (a in ANALYSES) {
    d <- qq[qq$analysis == a, ]; d <- d[order(d$expected_neglog10), ]
    lines(d$expected_neglog10, d$observed_neglog10, lwd = 2.2, col = COL[a])
  }
  ### the FDR line, where the analysis actually drew it
  th <- gif$neglog10_p_threshold[match(ANALYSES, gif$analysis)]
  for (i in seq_along(ANALYSES))
    if (!is.na(th[i])) abline(h = th[i], lty = 3, col = COL[ANALYSES[i]])
  ### the curves and the 1:1 line, for placing the legend clear of them
  dg <- seq(par("usr")[1], par("usr")[2], length.out = 200)
  qx <- c(qq$expected_neglog10[qq$analysis %in% ANALYSES], dg)
  qy <- c(qq$observed_neglog10[qq$analysis %in% ANALYSES], dg)
  qy[qy > par("usr")[4]] <- NA
  leg_args <- list(bty = "n", lwd = 2.2, col = COL[ANALYSES], cex = cex_axis,
                   legend = lab_of(ANALYSES))
  do.call(legend, c(list(do.call(clear_corner, c(list(qx, qy), leg_args))), leg_args))
}

panel_gif <- function(cex_lab = CEX_LAB, cex_axis = CEX_AXIS) {
  sw <- gif[grepl("riverside_sweep", gif$analysis), ]
  sw <- sw[order(sw$K), ]
  if (!nrow(sw)) { plot.new(); text(0.5, 0.5, "no sweep on disk"); return(invisible()) }
  panel(MAR_C, c(2.8, 0.7, 0))
  plot(sw$K, sw$gif, type = "b", pch = 21, bg = COLS[2], col = "grey20", cex = 1.8,
       lwd = 2, las = 1, bty = "l", xaxt = "n", ylim = range(c(1, sw$gif)) * c(0.98, 1.02),
       xlab = "Latent factors (K)", ylab = "Genomic inflation factor",
       cex.lab = cex_lab, cex.axis = cex_axis)
  axis(1, at = sw$K, cex.axis = cex_axis)
  par(new = TRUE)
  plot(sw$K, sw$n_significant / 1000, type = "b", pch = 22, bg = "grey75",
       col = "grey30", cex = 1.5, lty = 2, lwd = 2, axes = FALSE,
       xlab = "", ylab = "")
  axis(4, las = 1, cex.axis = cex_axis)
  ### las = 0 because panel() sets las = 1 for tick labels and mtext would
  ### otherwise draw this title horizontally, off the page
  mtext("Significant loci (thousands)", side = 4, line = 3.0 * MARF, cex = CEX_LAB,
        las = 0)
  legend("bottomright", bty = "n", cex = cex_axis, pch = c(21, 22), lty = c(1, 2),
         lwd = 2, pt.cex = 1.6, pt.bg = c(COLS[2], "grey75"),
         col = c("grey20", "grey30"),
         legend = c("inflation factor (left)", "significant loci (right)"))
}

draw <- list(a = panel_hist, b = panel_qq, c = panel_gif)


################### The figure ################################################

### The x and y axes of every panel are the same physical length. Each layout
### column is sized in inches as that panel's own margins plus one fixed plot
### width, so panel c can carry a wide right margin for its second axis without
### its inner plot shrinking, which is what happens when panels share a layout
### and differ in margins. The page is sized from the same numbers, and the
### inner plot dimensions are printed as each panel is drawn.
LINE_IN <- 0.2                                     ### one margin line at 12 pt
col_w   <- c(PLOT_W + sum(MAR_AB[c(2, 4)]) * MARF * LINE_IN,
             PLOT_W + sum(MAR_AB[c(2, 4)]) * MARF * LINE_IN,
             PLOT_W + sum(MAR_C[c(2, 4)])  * MARF * LINE_IN)
page_h  <- PLOT_H + sum(MAR_AB[c(1, 3)]) * MARF * LINE_IN + 0.5

### a little slack on the page, since the JPEG device rounds to whole pixels and
### a layout that fills the page exactly can come out a fraction too wide for it
save_fig(file.path(FIG_DIR, "quino_lfmm_diagnostics"), sum(col_w) + 0.3, page_h + 0.2,
         function() {
           layout(matrix(1:3, nrow = 1), widths = lcm(col_w * 2.54))
           for (nm in names(draw)) {
             draw[[nm]]()
             panel_tag(nm)   ### in the margin, where it cannot land on the legend
             cat(sprintf("panel %s inner plot: %.2f x %.2f in\n", nm,
                         par("pin")[1], par("pin")[2]))
           }
           layout(1)
         })

for (nm in names(draw)) {
  local({
    n <- nm
    save_fig(file.path(PANEL_DIR, paste0("quino_lfmm_", n)), 7.6, 6.0, draw[[n]])
  })
}


################### MANHATTAN PLOTS #############################################
### Drawn from lfmm_pvalues_thinned.csv, about 50,000 background loci per
### analysis plus every significant locus, not all 9,849,361 tested. File names
### carry "_thinned" so they cannot be confused with the full-locus figures
### made on the cluster.

################### Scaffold order ############################################

key <- read.csv(KEY_CSV, stringsAsFactors = FALSE)
key <- key[key$analysed %in% c(TRUE, "TRUE"), ]
key <- key[order(key$rank_by_length), ]
key$offset <- c(0, cumsum(as.numeric(key$length_bp))[-nrow(key)])
key$mid    <- key$offset + key$length_bp / 2
key$band   <- BAND[1 + seq_len(nrow(key)) %% 2]
GENOME <- sum(as.numeric(key$length_bp))


################### Load ######################################################

pv  <- read.csv(PVAL_CSV, stringsAsFactors = FALSE)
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

lab_manh <- function(a, pred = "") {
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


################### Panels ####################################################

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
  ttl <- if (!is.null(title)) title else lab_manh(a, pred)
  ### the title reports every significant locus, not the thinned subset drawn
  mtext(sprintf("%s, %s significant", ttl,
                format(n_sig_all, big.mark = ",")),
        side = 3, line = 0.4 * MARF, adj = 0, cex = CEX_TITLE)
}

### predictors present in the file, commonest first
PREDS <- names(sort(tapply(pv$sig[pv$predictor != ""],
                           pv$predictor[pv$predictor != ""], sum),
                    decreasing = TRUE))
cat("predictors:", paste(PRED_LAB[PREDS], collapse = ", "), "\n")


################### The figures ###############################################

### the joint test and the Riverside run
save_fig(file.path(FIG_DIR, "quino_lfmm_manhattan_thinned"), 13, 7.2, function() {
  layout(matrix(1:2, ncol = 1), heights = c(1, 1.18))
  manhattan(MANH_ANALYSES[1], show_chr = FALSE)
  manhattan(MANH_ANALYSES[2])
  layout(1)
})

### one panel per predictor, every panel over the same loci
save_fig(file.path(FIG_DIR, "quino_lfmm_manhattan_by_predictor_thinned"), 13,
         1.9 * length(PREDS) + 1.1, function() {
           layout(matrix(seq_along(PREDS), ncol = 1),
                  heights = c(rep(1, length(PREDS) - 1), 1.35))
           for (k in seq_along(PREDS))
             manhattan("full_per_predictor", pred = PREDS[k],
                       show_chr = k == length(PREDS))
           layout(1)
         })

### the same panels on their own, for talks
for (a in MANH_ANALYSES) local({
  an <- a
  save_fig(file.path(PANEL_DIR, paste0("quino_lfmm_manhattan_thinned_", an)), 11, 4.4,
           function() manhattan(an))
})
for (p in PREDS) local({
  pp <- p
  save_fig(file.path(PANEL_DIR, paste0("quino_lfmm_manhattan_thinned_", pp)), 11, 4.4,
           function() manhattan("full_per_predictor", pred = pp))
})


################### Numbers behind the figure #################################

cat("\n=== inflation and hits, every analysis ===\n")
print(data.frame(analysis = gif$analysis, K = gif$K,
                 predictor = ifelse(is.na(gif$predictor) | gif$predictor == "",
                                    "all", gif$predictor),
                 lambda = round(gif$gif, 3),
                 tested = gif$n_loci_tested, significant = gif$n_significant,
                 distributions = gif$distributions_available), row.names = FALSE)


################### Numbers behind the figures ################################

cat("\n=== significant loci and the FDR line ===\n")
for (a in MANH_ANALYSES)
  cat(sprintf("%-18s %7s significant, line at %.2f\n", lab_manh(a),
              format(sum(pv$analysis == a & pv$sig), big.mark = ","), line_of(a)))
for (p in PREDS)
  cat(sprintf("  %-16s %7s significant, line at %.2f\n", PRED_LAB[p],
              format(sum(pv$predictor == p & pv$sig), big.mark = ","),
              line_of("full_per_predictor", p)))

cat("\nWrote figures to", FIG_DIR, "\n")