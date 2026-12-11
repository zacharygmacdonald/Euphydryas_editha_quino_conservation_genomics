### Author: Zachary G. MacDonald (zmacdona@ucr.edu)
### Claude (Anthropic) was used to standardize and format this script.

### List of required packages
required.pkg <- c()
if (length(required.pkg)) lapply(required.pkg, library, character.only = TRUE)

### Set wd
### The folder holding the analysis tree that the paths below are relative to.
### Set QUINO_DATA to that folder, or run with it as the working directory.
DATA <- Sys.getenv("QUINO_DATA", ".")
setwd(DATA)

### Diagnostics of the LFMM2 genotype-environment association results:
### whether the latent factors control population structure.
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
### Paths
PAPER     <- "Euphydryas/quino/data/paper_data"
HIST_CSV  <- file.path(PAPER, "lfmm_pvalue_histograms.csv")
QQ_CSV    <- file.path(PAPER, "lfmm_qq_points.csv")
GIF_CSV   <- file.path(PAPER, "lfmm_gif_table.csv")
FIG_DIR   <- "Euphydryas/quino/figures/LFMM"
PANEL_DIR <- file.path(FIG_DIR, "panels")

SCALE  <- "controlled"    ### "controlled" or "raw", which p-values to draw
COLS   <- c("#8C3B1E", "#2C6FA8", "#6E8B3D", "#7D6B8C")

### analyses drawn in the first Manhattan figure, as named in the file


PRED_LAB <- c(continentality = "continentality", temp_winter = "winter temp.",
              temp_summer = "summer temp.", precip_winter = "winter precip.",
              precip_summer = "summer precip.", EVI_median = "veg. greenness",
              heatload = "solar heat load")

for (f in c(HIST_CSV, QQ_CSV, GIF_CSV)) if (!file.exists(f)) stop("missing input: ", f)
dir.create(FIG_DIR,   showWarnings = FALSE, recursive = TRUE)
dir.create(PANEL_DIR, showWarnings = FALSE, recursive = TRUE)

### figure_common.R holds save_fig, which writes every figure as a PDF and a
### JPEG, and sits beside this script.
SCRIPT_DIR <- local({
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(sub("^--file=", "", a[1])) else "local_r_scripts"
})
source(file.path(Sys.getenv("SCRIPT_DIR", SCRIPT_DIR), "figure_common.R"))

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

################### Numbers behind the figure #################################

cat("\n=== inflation and hits, every analysis ===\n")
print(data.frame(analysis = gif$analysis, K = gif$K,
                 predictor = ifelse(is.na(gif$predictor) | gif$predictor == "",
                                    "all", gif$predictor),
                 lambda = round(gif$gif, 3),
                 tested = gif$n_loci_tested, significant = gif$n_significant,
                 distributions = gif$distributions_available), row.names = FALSE)
