# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# differentiation_figure.R. Figure of isolation by distance and by
# environment: pairwise genetic distance against distance, partial residuals
# against the difference in summer temperature, both from refitted MLPE
# models, and the variance partition of distance and environment.
#
# Inputs:  $OUT_DIR/tables/quino_MLPE_pairs.csv and
#          $OUT_DIR/tables/quino_MLPE_variance_partition.csv (from
#          mlpe_landscape_models.R)
# Outputs: $OUT_DIR/figures/differentiation/quino_differentiation_panels.pdf and .jpg;
#          $OUT_DIR/figures/differentiation/panels/quino_differentiation_{a,b,c}.pdf
#          and .jpg
# Usage:   Rscript differentiation_figure.R

### Results figure for the differentiation analysis: what explains how
### genetically different two butterflies are.
###
### Three panels:
###
###   a  Does difference grow with distance? Every pair of butterflies, with
###      the fitted relationship. This is isolation by distance.
###   b  Does climate add anything? The same pairs after distance has been
###      taken out, against the difference in summer temperature between
###      their sites. A slope here is difference that distance cannot
###      explain, which is isolation by environment.
###   c  How much does each explain? The variance partition, as three bars.
###
### Panel b plots partial residuals rather than raw genetic distance, since
### climatically different sites also tend to be far apart: without removing
### distance first, panel b would mostly redraw panel a.
###
### Points are pairs of individuals, so they are not independent, and the
### lines are drawn from MLPE models rather than from ordinary regressions.
### The models are refitted here with the same structure as in
### mlpe_landscape_models.R, and the variance partition is read from that
### script's output.

required.pkg <- c("lme4", "Matrix")
pkgs.not.installed <- required.pkg[!sapply(required.pkg, function(p) require(p, character.only=T))]
if (length(pkgs.not.installed) > 0) install.packages(pkgs.not.installed, dependencies=TRUE)
lapply(required.pkg, library, character.only = TRUE)

script_dir <- function() {
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else getwd()
}
REPO     <- script_dir()
OUT_DIR  <- Sys.getenv("OUT_DIR",  file.path(REPO, "results"))

PAIRS_CSV <- file.path(OUT_DIR, "tables", "quino_MLPE_pairs.csv")
### every figure this script writes goes in its own subfolder, so the outputs
### of each script stay together
FIG_DIR   <- file.path(OUT_DIR, "figures", "differentiation")
PANEL_DIR <- file.path(FIG_DIR, "panels")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

### The variance partition, read from quino_MLPE_variance_partition.csv,
### written by mlpe_landscape_models.R: the two-set partition of distance and
### environment.
VP_CSV <- file.path(OUT_DIR, "tables", "quino_MLPE_variance_partition.csv")
stopifnot(file.exists(VP_CSV))
vp_tab <- read.csv(VP_CSV, stringsAsFactors = FALSE)
vp_tab <- vp_tab[vp_tab$partition == "distance + environment", ]
vp_get <- function(f) { v <- vp_tab$R2m[vp_tab$fraction == f]
if (length(v) != 1) stop("no '", f, "' row in ", VP_CSV); v }
VP <- c("Distance"    = vp_get("distance alone"),
        "Environment" = vp_get("environment alone"),
        "Shared"      = vp_get("shared by distance and environment"))
cat("variance partition:", paste(names(VP), round(VP, 4), collapse = ", "), "\n")

### Points are colored by the difference in elevation between the two sites,
### in four classes, so any pattern by elevation difference is visible in
### either panel. A difference is a magnitude rather than a position, so the
### warm to cool ramp used elsewhere for elevation itself would be misleading
### here; a single-hue sequential ramp, pale for small differences and dark for
### large, shows magnitude without implying direction. The bars stay gray,
### since they are shares of one quantity.
ELEV_BREAKS <- c(0, 200, 500, 1000, Inf)
ELEV_LABS   <- c("< 200", "200 to 500", "500 to 1000", "> 1000")
ELEV_COLS   <- c("#D9E3EC", "#9CB7CE", "#5B7C99", "#2C4A63")
BAR         <- "grey75"

stopifnot(file.exists(PAIRS_CSV))
dir.create(PANEL_DIR, showWarnings = FALSE, recursive = TRUE)

pw <- read.csv(PAIRS_CSV, stringsAsFactors = FALSE)
cat("pairs:", nrow(pw), "\n")

pw$elev_class <- cut(pw$env_elevation, breaks = ELEV_BREAKS, labels = ELEV_LABS,
                     include.lowest = TRUE)
pw$col <- adjustcolor(ELEV_COLS[as.integer(pw$elev_class)], 0.55)
cat("pairs per elevation class:\n"); print(table(pw$elev_class))

elev_legend <- function(where = "topleft", cex = 1.2) {
  legend(where, bty = "n", pch = 16, col = ELEV_COLS, legend = ELEV_LABS,
         title = "Elevation difference (m)", cex = cex, pt.cex = 1.8)
}


### The MLPE fits the lines come from
###
### Same model as the analysis: each individual is a random effect and every
### pair carries the random effects of both its members.

n_ind <- max(c(pw$i, pw$j))
ZZ <- Matrix::sparseMatrix(i = c(pw$i, pw$j), j = rep(seq_len(nrow(pw)), 2),
                           x = 1, dims = c(n_ind, nrow(pw)))
grp <- factor(rep_len(seq_len(n_ind), nrow(pw)), levels = seq_len(n_ind))

mlpe <- function(X) {
  dat <- data.frame(y = pw$gen, grp = grp)
  for (nm in names(X)) dat[[nm]] <- X[[nm]]
  form <- as.formula(paste("y ~", paste(names(X), collapse = " + "), "+ (1 | grp)"))
  mf <- lme4::lFormula(form, data = dat, REML = FALSE)
  mf$reTrms$Zt <- ZZ
  dfun <- do.call(lme4::mkLmerDevfun, mf)
  lme4::mkMerMod(environment(dfun), lme4::optimizeLmer(dfun), mf$reTrms, fr = mf$fr)
}

### the straight-line model, used only for the kilometer equivalence printed
### below: a fixed number of kilometers per degree needs distance in
### kilometers, not on the log-like resistance scale
m_km <- mlpe(data.frame(km = pw$geo_km, temp = pw$env_temp_summer))
cf_km <- lme4::fixef(m_km)
### the predictors are not standardized here, so both coefficients are per
### unit and the equivalence is their plain ratio
KM_PER_DEG <- unname(cf_km["temp"] / cf_km["km"])
cat(sprintf("1 degree C of summer temperature = %.1f km\n", KM_PER_DEG))

m_d  <- mlpe(data.frame(distance = pw$cs_flat))
m_dt <- mlpe(data.frame(distance = pw$cs_flat, temp = pw$env_temp_summer))
cf_d <- lme4::fixef(m_d); cf_dt <- lme4::fixef(m_dt)

### Panel b is a partial residual plot, and what is taken out of the points has
### to match what the line leaves in, or the two describe different quantities.
### Two things are removed. The distance effect, at its mean, so the cloud keeps
### the scale and location of genetic distance. And each pair's two individual
### random effects: MLPE gives every butterfly its own offset, so part of any
### pair's distance is "these two are generally distant from everyone", which
### the fitted temperature slope does not describe. Leaving that in the points
### while removing it from the slope would make the cloud steeper and wider
### than the line.
re_dt <- lme4::ranef(m_dt)$grp[, 1]
pw$re_pair <- re_dt[pw$i] + re_dt[pw$j]
pw$resid_d <- pw$gen - cf_dt["distance"] * (pw$cs_flat - mean(pw$cs_flat)) - pw$re_pair
cat(sprintf("individual random effects span %.4f to %.4f, %.0f%% of the spread in genetic distance\n",
            min(re_dt), max(re_dt), 100 * sd(pw$re_pair) / sd(pw$gen)))

### Panel a draws its line against kilometers while the model is fitted on
### resistance, and the two are not perfectly monotone: a slightly more distant
### pair can have slightly lower resistance, so a line drawn through ordered
### pairs would zigzag. Resistance on a uniform surface rises with the log of
### distance, closely enough to describe the relationship (R2 printed below),
### so the curve is drawn through that fit instead.
### pairs from the same site sit at zero distance, which has no logarithm, so
### the fit uses the between-site pairs; the curve is drawn over their range
btw <- pw[pw$geo_km > 0, ]
km_fit <- lm(cs_flat ~ log(geo_km), data = btw)
cat(sprintf("resistance against log distance: R2 = %.3f\n", summary(km_fit)$r.squared))

### figure_common.R holds save_fig, which writes every figure as a PDF and a
### JPEG, and sits beside this script.
source(file.path(REPO, "figure_common.R"))

### Panels
###
### Every panel fixes par("cex") at 1, because R drops it to 0.66 inside a
### layout with three columns and the sizes below would otherwise render
### smaller in the combined figure than in the standalone panels.

CEX_LAB  <- 1.45   ### axis titles
CEX_AXIS <- 1.25   ### tick labels
CEX_LEG  <- 1.2    ### legends and bar labels
### mgp gives both axes the same title distance in lines, but the y tick
### labels are wide and the x tick labels only one line tall, so that leaves a
### larger gap under the x axis. The x titles are drawn closer to match.
XLAB_LINE <- 2.9

### Panels a and b share one y range so they can be read against each other,
### and both run high enough to leave the top left corner clear for the panel
### letter.
YLIM_AB <- c(0.140, 0.175)
### panel c runs to the next 5% above the tallest bar plus room for its label
### and the panel letter
YLIM_C  <- c(0, 5 * ceiling(max(VP) * 100 * 1.15 / 5))

### the panel letter, in the top left corner of the plot region, as in the
### other figures
panel_tag <- function(tag) {
  u <- par("usr")
  text(u[1] + 0.04 * diff(u[1:2]), u[4] - 0.05 * diff(u[3:4]), tag,
       cex = CEX_LAB * 1.5, adj = c(0, 1))
}

panel_a <- function() {
  par(mar = c(4.6, 5.8, 1.2, 1.6), mgp = c(4.0, 0.9, 0), cex = 1)
  plot(pw$geo_km, pw$gen, pch = 16, cex = 1.3, col = pw$col, ylim = YLIM_AB,
       xlab = "", ylab = "Genetic distance",
       las = 1, cex.lab = CEX_LAB, cex.axis = CEX_AXIS)
  panel_tag("a")
  title(xlab = "Distance between sites (km)", line = XLAB_LINE, cex.lab = CEX_LAB)
  ### one legend for the whole figure, in the first panel
  elev_legend("bottomright")
  ### a grid of distances, converted to resistance through the fit above, then
  ### through the model, so the curve is smooth and comes from the fitted model
  xs <- 10^seq(log10(min(btw$geo_km)), log10(max(btw$geo_km)), length.out = 200)
  rs <- predict(km_fit, newdata = data.frame(geo_km = xs))
  lines(xs, cf_d["(Intercept)"] + cf_d["distance"] * rs, lwd = 3.4, col = "grey15")
}

### the residuals in bins of temperature difference, which show the trend:
### the overlapping points of every pair cannot show a slope, and bins expose
### curvature that a straight line would hide
NBIN <- 10
bin_means <- function() {
  br <- quantile(pw$env_temp_summer, seq(0, 1, length.out = NBIN + 1))
  br <- unique(br)
  b  <- cut(pw$env_temp_summer, br, include.lowest = TRUE)
  do.call(rbind, lapply(split(pw, b), function(d) {
    se <- sd(d$resid_d) / sqrt(nrow(d))
    data.frame(x = mean(d$env_temp_summer), y = mean(d$resid_d),
               lo = mean(d$resid_d) - 1.96 * se, hi = mean(d$resid_d) + 1.96 * se,
               n = nrow(d))
  }))
}

SHOW_BINS <- FALSE     ### binned means over the cloud; off by default

panel_b <- function() {
  par(mar = c(4.6, 5.8, 1.2, 1.6), mgp = c(4.0, 0.9, 0), cex = 1)
  plot(pw$env_temp_summer, pw$resid_d, pch = 16, cex = 1.3, col = pw$col,
       ylim = YLIM_AB, xlab = "", ylab = "Genetic distance (distance removed)",
       las = 1, cex.lab = CEX_LAB, cex.axis = CEX_AXIS)
  panel_tag("b")
  title(xlab = expression(paste("Difference in summer temperature (", degree, "C)")),
        line = XLAB_LINE, cex.lab = CEX_LAB)
  
  xs <- seq(min(pw$env_temp_summer), max(pw$env_temp_summer), length.out = 100)
  lines(xs, cf_dt["(Intercept)"] + cf_dt["distance"] * mean(pw$cs_flat) +
          cf_dt["temp"] * xs, lwd = 3.4, col = "grey15")
  
  if (SHOW_BINS) {
    bm <- bin_means()
    segments(bm$x, bm$lo, bm$x, bm$hi, lwd = 2.4, col = "grey15")
    points(bm$x, bm$y, pch = 21, cex = 2.2, lwd = 1.4, bg = "white", col = "grey15")
  }
}

panel_c <- function() {
  par(mar = c(4.6, 5.8, 1.2, 1.6), mgp = c(4.0, 0.9, 0), cex = 1)
  bp <- barplot(VP * 100, ylim = YLIM_C, las = 1,
                col = BAR, border = "grey25",
                ylab = "Variation explained (%)",
                cex.lab = CEX_LAB, cex.axis = CEX_AXIS, cex.names = CEX_AXIS)
  text(bp, VP * 100 + diff(YLIM_C) * 0.03,
       paste0(round(VP * 100), "%"), cex = CEX_LEG, col = "grey20")
  panel_tag("c")
}

draw <- list(a = panel_a, b = panel_b, c = panel_c)

### combined figure
### Each panel is square: pty = "s" fixes the plot region to 1:1 whatever the
### page shape, so the smaller dimension sets the size. Three columns across 17
### inches leave about 4.2 inches of plot width per panel, so the page height is
### set to that plus the top and bottom margins; any taller and the extra is
### blank space above and below the panels.
save_fig(file.path(FIG_DIR, "quino_differentiation_panels"), 17, 5.6, function() {
  par(mfrow = c(1, 3), pty = "s", oma = c(0, 0, 0, 0.8))
  for (f in draw) f()
  par(mfrow = c(1, 1), pty = "m", oma = c(0, 0, 0, 0))
})

### one file per panel, for presentations
for (nm in names(draw)) {
  local({
    n <- nm
    save_fig(file.path(PANEL_DIR, paste0("quino_differentiation_", n)), 6.8, 6.8,
             function() { par(pty = "s"); draw[[n]]() })
  })
}

cat("\ndistance effect per unit:", signif(cf_dt["distance"], 3),
    "| summer temperature effect per degree:", signif(cf_dt["temp"], 3), "\n")
cat("Wrote", file.path(FIG_DIR, "quino_differentiation_panels"), ".pdf and .jpg\n")
cat("Wrote three panel files to", PANEL_DIR, "\n")