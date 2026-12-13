# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# rda_ordination_figure.R. Draws the redundancy analysis ordination of the
# genotype-environment association: individuals on the first two constrained
# axes, colored by locality elevation, with the environmental predictors as
# vectors.
#
# Inputs:  $OUT_DIR/figure_tables/gea_rda_site_scores.csv,
#          $OUT_DIR/figure_tables/gea_rda_biplot_scores.csv, and
#          $OUT_DIR/figure_tables/metadata_individuals.csv (from
#          figure_data_tables.R)
# Outputs: $OUT_DIR/figures/GEA/quino_gea_rda.{pdf,jpg}
# Usage:   Rscript rda_ordination_figure.R

### Supplementary figure for the genotype-environment association: the
### redundancy analysis ordination, individuals on the first two constrained
### axes colored by locality elevation, with the environmental predictors as
### vectors. One panel, so no panel letter.

### Paths
### Every path is built from the repository folder, which holds this script
### and figure_common.R, and from OUT_DIR, under which the tables written by
### figure_data_tables.R are read and every figure is written.
script_dir <- function() {
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else getwd()
}
REPO     <- script_dir()
OUT_DIR  <- Sys.getenv("OUT_DIR",  file.path(REPO, "results"))

TABLE_DIR     <- file.path(OUT_DIR, "figure_tables")
SITE_CSV  <- file.path(TABLE_DIR, "gea_rda_site_scores.csv")
BIPLOT    <- file.path(TABLE_DIR, "gea_rda_biplot_scores.csv")
IND_CSV   <- file.path(TABLE_DIR, "metadata_individuals.csv")
FIG_DIR   <- file.path(OUT_DIR, "figures", "GEA")

### the elevation ramp used by every other figure, warm low and cool high
RAMP <- colorRampPalette(c("#C57B57", "#E0C097", "#A9B7C0", "#5B7C99"))
NCOL <- 100

for (f in c(SITE_CSV, BIPLOT, IND_CSV))
  if (!file.exists(f)) stop("missing input: ", f)
dir.create(FIG_DIR,   showWarnings = FALSE, recursive = TRUE)

### figure_common.R holds save_fig, which writes every figure as a PDF and a
### JPEG, and sits beside this script.
source(file.path(REPO, "figure_common.R"))

### readable names for the predictors, matching the other tables
pretty_var <- function(x) {
  m <- c(continentality = "continentality", temp_summer = "summer temp.",
         temp_winter = "winter temp.", precip_summer = "summer precip.",
         precip_winter = "winter precip.", EVI_median = "veg. greenness",
         heatload = "solar heat load", elevation = "elevation")
  out <- unname(m[x]); ifelse(is.na(out), x, out)
}


### Load

st  <- read.csv(SITE_CSV,  stringsAsFactors = FALSE)
bp  <- read.csv(BIPLOT,    stringsAsFactors = FALSE)
ind <- read.csv(IND_CSV,   stringsAsFactors = FALSE)

### individuals colored by the elevation of their locality
st$elev   <- ind$elev_m[match(st$sample, ind$sample)]
elev_rng  <- range(ind$elev_m)
pal       <- RAMP(NCOL)
st$col    <- pal[pmax(1, pmin(NCOL, ceiling((st$elev - elev_rng[1]) /
                                              diff(elev_rng) * NCOL)))]
bp$label  <- pretty_var(bp$variable)

cat("individuals in the ordination:", nrow(st), "\n")


### Panel

panel_a <- function(cex_lab = 1.35, cex_axis = 1.1) {
  par(mar = c(5.0, 5.4, 1.4, 1.2), mgp = c(3.2, 0.8, 0))
  lim <- range(c(st$RDA1, st$RDA2)) * 1.15
  plot(st$RDA1, st$RDA2, pch = 21, bg = st$col, col = "gray25", cex = 1.7, lwd = 0.8,
       xlim = lim, ylim = lim, asp = 1, las = 1,
       xlab = "RDA1", ylab = "RDA2", cex.lab = cex_lab, cex.axis = cex_axis)
  abline(h = 0, v = 0, lty = 3, col = "gray70")
  ### predictor vectors, scaled to the span of the individual scores
  k <- 0.75 * max(abs(lim)) / max(sqrt(bp$RDA1^2 + bp$RDA2^2))
  arrows(0, 0, bp$RDA1 * k, bp$RDA2 * k, length = 0.09, lwd = 2, col = "gray20")
  text(bp$RDA1 * k * 1.12, bp$RDA2 * k * 1.12, bp$label, cex = cex_axis * 0.95,
       col = "gray10")
  
  ### the points carry elevation, so the panel needs its own scale: a short
  ### horizontal bar in the bottom right corner, labeled at both ends
  u  <- par("usr")
  x0 <- u[1] + 0.58 * diff(u[1:2]); x1 <- u[1] + 0.94 * diff(u[1:2])
  y0 <- u[3] + 0.07 * diff(u[3:4]); y1 <- y0 + 0.030 * diff(u[3:4])
  xs <- seq(x0, x1, length.out = NCOL + 1)
  rect(xs[-length(xs)], y0, xs[-1], y1, col = pal, border = NA)
  rect(x0, y0, x1, y1, border = "gray35", lwd = 0.8)
  text(c(x0, x1), y0 - 0.018 * diff(u[3:4]), round(elev_rng), pos = 1,
       cex = cex_axis * 0.9, col = "gray20")
  text((x0 + x1) / 2, y1 + 0.012 * diff(u[3:4]), "elevation (m)", pos = 3,
       cex = cex_axis * 0.9, col = "gray20")
}

### The figure

save_fig(file.path(FIG_DIR, "quino_gea_rda"), 7.0, 6.6, panel_a)

cat("\nWrote figures to", FIG_DIR, "\n")