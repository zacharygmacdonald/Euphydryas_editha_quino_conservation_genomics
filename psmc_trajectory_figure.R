# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# psmc_trajectory_figure.R. Draws PSMC effective population size trajectories
# for the 25 genomes over the supported time range, with group medians and
# interquartile bands, at one and two years per generation and at both -r
# settings, and prints the spread between genomes and what it tracks.
#
# Inputs:  $OUT_DIR/figure_tables/psmc_trajectories.csv,
#          $OUT_DIR/figure_tables/psmc_kept_intervals.csv,
#          $OUT_DIR/figure_tables/psmc_fitted.csv (optional), and
#          $OUT_DIR/figure_tables/metadata_individuals.csv (from
#          figure_data_tables.R)
# Outputs: $OUT_DIR/figures/psmc/quino_psmc{,_gen2,_r20}.{pdf,jpg},
#          $OUT_DIR/figures/psmc/panels/quino_psmc_{individuals,bands}.{pdf,jpg}
# Usage:   Rscript psmc_trajectory_figure.R

### Effective population size through time, from PSMC run on 25 Quino genomes,
### one per sampled locality. Each line is one genome: PSMC reads the spacing of
### heterozygous sites along a single diploid genome, so agreement among
### independent genomes is the evidence for a shared history.
###
### Trimming. Only intervals with enough recombination events behind them are
### drawn. psmc_trajectories_and_diagnostics.py keeps a parameter block only
### when every genome clears its event threshold (MIN_EVENTS) in every
### interval of it, and the kept range is the longest run of consecutive kept
### blocks. Cutting on block boundaries matters because PSMC was run with
### -p 4+25*2+4+6, so consecutive intervals share one estimate, and cutting
### inside a block would plot half of one. The range is read from psmc_kept_intervals.csv for each
### -r setting, and its limits and event counts are printed below. Intervals
### outside it are dropped because their estimates rest on too few events: the
### most recent block and the ancient tail would otherwise dominate the axis.
###
### Steps, not lines. The curve is a step function over parameter blocks, so
### it is drawn with type = "s"; a smooth line through 64 points would imply
### resolution that does not exist.
###
### Every genome's line, and the group medians and bands, cover the kept range
### and nothing outside it. The coefficient of variation between genomes is
### printed for the most recent kept block and for the rest of the range.
###
### What the spread between genomes reflects. PSMC sets its size scale as
### N0 = theta / (4 mu) / bin, with theta fitted from each genome, so a
### genome's curve is expected to track its own heterozygosity. The
### correlations of recent size with heterozygosity, depth, and elevation,
### and of curve height with callable fraction after heterozygosity is held
### out, are printed below.
###
### Generation time. Euphydryas editha is univoltine, but some larvae repeat
### diapause for a further year, so the main figure uses one year per
### generation and the supplement two.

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
PSMC_CSV  <- file.path(TABLE_DIR, "psmc_trajectories.csv")
FIT_CSV   <- file.path(TABLE_DIR, "psmc_fitted.csv")
KEPT_CSV  <- file.path(TABLE_DIR, "psmc_kept_intervals.csv")
IND_CSV   <- file.path(TABLE_DIR, "metadata_individuals.csv")
FIG_DIR   <- file.path(OUT_DIR, "figures", "psmc")
PANEL_DIR <- file.path(FIG_DIR, "panels")

R_MAIN   <- 10              ### -r 10 is the main result, -r 20 supplementary
GEN_MAIN <- 1               ### years per generation, main text
GEN_SUPP <- 2               ### years per generation, supplement
GROUP_BY <- "elevation"     ### "elevation" or "county"

### Genomes are colored by the elevation of their locality, on the same warm
### to cool ramp as every other figure, so a locality keeps one color across
### the paper. Group medians are drawn in the color of each group's mean
### elevation, which puts them on the same scale rather than introducing a
### second one.
RAMP <- colorRampPalette(c("#C57B57", "#E0C097", "#A9B7C0", "#5B7C99"))
NCOL <- 100
GLAB <- c("Riverside" = "Riverside County", "San Diego" = "San Diego County",
          "Low" = "Low elevation", "High" = "High elevation")

for (f in c(PSMC_CSV, IND_CSV, KEPT_CSV)) if (!file.exists(f)) stop("missing input: ", f)
dir.create(FIG_DIR,   showWarnings = FALSE, recursive = TRUE)
dir.create(PANEL_DIR, showWarnings = FALSE, recursive = TRUE)

### figure_common.R holds save_fig, which writes every figure as a PDF and a
### JPEG, and sits beside this script.
source(file.path(REPO, "figure_common.R"))


### Load, group, and trim

ps  <- read.csv(PSMC_CSV, stringsAsFactors = FALSE)
ind <- read.csv(IND_CSV,  stringsAsFactors = FALSE)
ind$county <- ifelse(ind$county %in% c("SanDiego", "San Diego"), "San Diego", "Riverside")

ps$group <- if (GROUP_BY == "county") ind$county[match(ps$sample, ind$sample)] else
  ind$elevation_group[match(ps$sample, ind$sample)]
if (anyNA(ps$group)) stop("samples missing from the metadata: ",
                          paste(unique(ps$sample[is.na(ps$group)]), collapse = ", "))

### elevation, and its color, per genome
ps$elev <- ind$elev_m[match(ps$sample, ind$sample)]
ELEV_RNG <- range(ind$elev_m)
PAL      <- RAMP(NCOL)
elev_col <- function(z) PAL[pmax(1, pmin(NCOL, ceiling((z - ELEV_RNG[1]) /
                                                         diff(ELEV_RNG) * NCOL)))]
ps$col <- elev_col(ps$elev)

### The kept range for each -r, as psmc_trajectories_and_diagnostics.py found it
kept <- read.csv(KEPT_CSV, stringsAsFactors = FALSE)
range_of <- function(r) {
  x <- kept[as.character(kept$r) == as.character(r), ]
  if (nrow(x) != 1) stop("no single kept range for -r ", r, " in ", KEPT_CSV)
  x
}
### one -r setting at a time, and only the supported intervals
trim <- function(d, r) {
  x <- range_of(r)
  d[d$r == r & d$k >= x$k_first & d$k <= x$k_last, ]
}
R_SUPP <- setdiff(unique(ps$r), R_MAIN)[1]
main <- trim(ps, R_MAIN)
supp <- trim(ps, R_SUPP)

for (rr in c(R_MAIN, R_SUPP)) {
  x <- range_of(rr); d <- trim(ps, rr)
  cat(sprintf("at -r %g: %d genomes, k %d to %d, %s to %s generations (earliest and latest over all genomes, each on its own time scale)\n",
              rr, length(unique(d$sample)), x$k_first, x$k_last,
              formatC(min(d$generations), format = "d", big.mark = ","),
              formatC(max(d$generations), format = "d", big.mark = ",")))
  cat(sprintf("  threshold %s events in every genome; fewest in the kept range %s; at k %s, just before it, %s\n",
              formatC(x$min_events, format = "d", big.mark = ","),
              formatC(x$min_events_in_range, format = "d", big.mark = ","),
              x$k_before, formatC(x$min_events_k_before, format = "d", big.mark = ",")))
}

### the fitted mutation to recombination ratio, which is what the methods quote
if (file.exists(FIT_CSV)) {
  ft <- read.csv(FIT_CSV, stringsAsFactors = FALSE)
  for (rr in sort(unique(ft$r)))
    cat(sprintf("fitted theta/rho at -r %g: median %.2f, range %.2f to %.2f; median N0 %s\n",
                rr, median(ft$theta_rho_ratio[ft$r == rr]),
                min(ft$theta_rho_ratio[ft$r == rr]), max(ft$theta_rho_ratio[ft$r == rr]),
                formatC(median(ft$N0[ft$r == rr]), format = "d", big.mark = ",")))
  if (any(!ft$converged)) cat("WARNING: some runs did not converge\n")
}


### Axes

### Ticks fall on round numbers, 1, 2, and 5 times each power of ten, keeping
### those inside the range being drawn. Ticks spaced evenly in log space fall
### on values that are hard to read, and decades alone give too few labels
### when a curve spans less than one decade. If the round values leave fewer
### than three labels, 1.5, 3, and 7 times each power of ten are added.
nice_set <- function(lim, mult = c(1, 2, 5)) {
  dec <- 10^(floor(log10(lim[1])) : ceiling(log10(lim[2])))
  sort(unique(as.vector(outer(mult, dec))))
}

log_ticks <- function(lim, min_n = 3) {
  tk <- nice_set(lim)
  tk <- tk[tk >= lim[1] & tk <= lim[2]]
  if (length(tk) < min_n) {
    tk <- nice_set(lim, c(1, 1.5, 2, 3, 5, 7))
    tk <- tk[tk >= lim[1] & tk <= lim[2]]
  }
  tk
}

### the axis limits snapped outward to the nearest round values, so the first
### and last ticks sit on the ends of the axis rather than inside it
nice_range <- function(lim) {
  dec <- 10^((floor(log10(lim[1])) - 1):(ceiling(log10(lim[2])) + 1))
  tk  <- sort(as.vector(outer(c(1, 2, 5), dec)))
  c(max(tk[tk <= lim[1]]), min(tk[tk >= lim[2]]))
}

draw_axes <- function(xlim, ylim, gen_time, cex_axis = 1.0, cex_lab = 1.15) {
  xt  <- log_ticks(xlim)
  xlb <- ifelse(xt >= 1e6, paste0(xt / 1e6, " Myr"), paste0(xt / 1e3, " kyr"))
  axis(1, at = xt, labels = xlb, cex.axis = cex_axis)
  axis(1, at = as.vector(outer(2:9, 10^(floor(log10(xlim[1])):ceiling(log10(xlim[2]))))),
       labels = FALSE, tcl = -0.3)
  ### Ne is labeled in millions, which keeps the tick labels short
  yt <- log_ticks(ylim)
  axis(2, at = yt, labels = formatC(yt / 1e6, format = "fg", digits = 2),
       las = 1, cex.axis = cex_axis)
  axis(2, at = as.vector(outer(2:9, 10^(floor(log10(ylim[1])):ceiling(log10(ylim[2]))))),
       labels = FALSE, tcl = -0.3)
  mtext(sprintf("Years before present (%g year%s per generation)",
                gen_time, if (gen_time == 1) "" else "s"),
        side = 1, line = 3.2, cex = cex_lab)
  mtext(expression("Effective population size ("*italic(N)[e]*", millions)"),
        side = 2, line = 4.0, cex = cex_lab)
}

### median and interquartile band per group, on the trimmed range only
bands <- function(d, xlim, n = 400) {
  gr <- 10^seq(log10(xlim[1]), log10(xlim[2]), length.out = n)
  lapply(split(d, d$group), function(g) {
    m <- sapply(unique(g$sample), function(s) {
      x <- g[g$sample == s, ]; x <- x[order(x$years), ]
      approx(x$years, x$Ne, xout = gr, method = "constant", rule = 1, f = 0)$y
    })
    if (is.null(dim(m))) m <- matrix(m, ncol = 1)
    keep <- rowSums(!is.na(m)) == ncol(m)
    if (!any(keep)) return(NULL)
    q <- t(apply(m[keep, , drop = FALSE], 1, quantile, c(0.25, 0.5, 0.75)))
    list(x = gr[keep], lo = q[, 1], mid = q[, 2], hi = q[, 3])
  })
}


### The figure

draw_psmc <- function(d, gen_time = GEN_MAIN, show = c("individuals", "bands"),
                      legend_pos = "topright", cex_axis = 1.0, cex_lab = 1.15,
                      cex_leg = 0.95) {
  d$years <- d$generations * gen_time
  xlim <- nice_range(range(d$years))
  ylim <- nice_range(range(d$Ne))
  grp  <- names(GLAB)[names(GLAB) %in% unique(d$group)]
  gcol <- sapply(grp, function(g) elev_col(mean(d$elev[d$group == g])))
  bd   <- if ("bands" %in% show) bands(d, xlim) else NULL
  
  par(mar = c(5.2, 6.2, 1.6, 1.4), mgp = c(3, 0.7, 0))
  plot(NA, xlim = xlim, ylim = ylim, log = "xy", xaxt = "n", yaxt = "n",
       bty = "l", xlab = "", ylab = "")
  draw_axes(xlim, ylim, gen_time, cex_axis, cex_lab)
  
  if (!is.null(bd))
    for (g in grp) if (!is.null(bd[[g]]))
      polygon(c(bd[[g]]$x, rev(bd[[g]]$x)), c(bd[[g]]$lo, rev(bd[[g]]$hi)),
              col = adjustcolor(gcol[g], 0.18), border = NA)
  
  if ("individuals" %in% show)
    for (s in unique(d$sample)) {
      x <- d[d$sample == s, ]; x <- x[order(x$years), ]
      a <- if (!is.null(bd)) 0.55 else 0.9
      lines(x$years, x$Ne, type = "s", lwd = 1.3, col = adjustcolor(x$col[1], a))
    }
  
  if (!is.null(bd))
    for (g in grp) if (!is.null(bd[[g]]))
      lines(bd[[g]]$x, bd[[g]]$mid, type = "s", lwd = 3.2, col = gcol[g])
  
  ### only the two median lines are named here; the elevation scale is the
  ### color bar to the right of the panel
  if (!identical(legend_pos, "n"))
    legend(legend_pos, lwd = 3.0, col = gcol[grp], legend = paste(GLAB[grp], "median"),
           bty = "n", cex = cex_leg)
}

### The elevation color bar sits in its own column to the right of the panel,
### exactly as in the PCA figure, so it never lands on the curves and the two
### figures carry the same scale in the same place.
color_bar <- function(cex_axis = 1.2, cex_lab = 1.15) {
  par(mar = c(6, 0.2, 3, 4.2))
  plot(NA, xlim = c(0, 1), ylim = ELEV_RNG, axes = FALSE, xlab = "", ylab = "",
       xaxs = "i", yaxs = "i")
  ys <- seq(ELEV_RNG[1], ELEV_RNG[2], length.out = NCOL + 1)
  rect(0, ys[-length(ys)], 0.42, ys[-1], col = PAL, border = NA)
  ticks <- seq(ceiling(ELEV_RNG[1] / 200) * 200, floor(ELEV_RNG[2] / 200) * 200, by = 200)
  axis(4, at = ticks, las = 1, cex.axis = cex_axis, pos = 0.42, tcl = -0.3,
       lwd = 0, lwd.ticks = 0.9)
  mtext("Elevation (m)", side = 4, line = 2.9, cex = cex_lab)
}

### one panel plus the bar, the layout used for every figure below
with_bar <- function(draw) {
  layout(matrix(c(1, 2), nrow = 1), widths = c(1, 0.17))
  draw()
  color_bar()
  layout(1)
}

### main text, one year per generation
save_fig(file.path(FIG_DIR, "quino_psmc"), 9.4, 6.0,
         function() with_bar(function() draw_psmc(main, GEN_MAIN, cex_axis = 1.1,
                                                  cex_lab = 1.25)))

### supplement, two years per generation
save_fig(file.path(FIG_DIR, "quino_psmc_gen2"), 9.4, 6.0,
         function() with_bar(function() draw_psmc(main, GEN_SUPP, cex_axis = 1.1,
                                                  cex_lab = 1.25)))

### supplement, the other starting ratio
if (nrow(supp))
  save_fig(file.path(FIG_DIR, "quino_psmc_r20"), 9.4, 6.0,
           function() with_bar(function() draw_psmc(supp, GEN_MAIN, cex_axis = 1.1,
                                                    cex_lab = 1.25)))

### single-panel versions
save_fig(file.path(PANEL_DIR, "quino_psmc_individuals"), 9.4, 6.0,
         function() with_bar(function() draw_psmc(main, GEN_MAIN, show = "individuals")))
save_fig(file.path(PANEL_DIR, "quino_psmc_bands"), 9.4, 6.0,
         function() with_bar(function() draw_psmc(main, GEN_MAIN, show = "bands")))


### Numbers behind the figure

cat("\nBy group, kept intervals only\n")
print(do.call(rbind, lapply(split(main, main$group), function(d)
  data.frame(group = d$group[1], genomes = length(unique(d$sample)),
             Ne_min = round(min(d$Ne)), Ne_median = round(median(d$Ne)),
             Ne_max = round(max(d$Ne))))), row.names = FALSE)

### median Ne at the most recent kept interval relative to its peak, measured
### at matched intervals across genomes rather than at each genome's own
### extremes, which would compare different intervals
med_k <- do.call(rbind, lapply(split(main, main$k), function(d)
  data.frame(k = d$k[1], generations = median(d$generations),
             Ne = median(d$Ne))))
hi <- med_k[which.max(med_k$Ne), ]; lo <- med_k[med_k$k == range_of(R_MAIN)$k_first, ]
cat(sprintf("\nmedian Ne peaks at %s around %s generations; at the first kept interval, %s generations, it is %s, %.0f%% of the peak\n",
            formatC(hi$Ne, format = "d", big.mark = ","),
            formatC(hi$generations, format = "d", big.mark = ","),
            formatC(lo$generations, format = "d", big.mark = ","),
            formatC(lo$Ne, format = "d", big.mark = ","),
            100 * lo$Ne / hi$Ne))

### Spread between genomes, and what it tracks, at the main -r
x  <- range_of(R_MAIN)
cv <- function(v) sd(v) / mean(v)
cvk <- tapply(main$Ne, main$k, cv)
k1  <- x$k_first:(x$k_first + x$first_block_size - 1)
cat(sprintf("\ncoefficient of variation of Ne across genomes: first kept block (k %d to %d) %.3f, rest of the range median %.3f\n",
            min(k1), max(k1), median(cvk[as.character(k1)]),
            median(cvk[!names(cvk) %in% as.character(k1)])))
need <- c("het", "mean_depth", "elev_m", "callable_fraction")
if (all(need %in% names(ind))) {
  g   <- sort(unique(main$sample))
  cvr <- ind[match(g, ind$sample), need]
  rec <- main$Ne[main$k == x$k_first][match(g, main$sample[main$k == x$k_first])]
  hgt <- tapply(main$Ne, main$sample, mean)[g]
  pr  <- function(a, b, z) { r <- cor(cbind(a, b, z))
    (r[1, 2] - r[1, 3] * r[2, 3]) / sqrt((1 - r[1, 3]^2) * (1 - r[2, 3]^2)) }
  cat(sprintf("recent Ne against heterozygosity r = %+.2f; heterozygosity against depth r = %+.2f; recent Ne against elevation r = %+.2f\n",
              cor(rec, cvr$het), cor(cvr$het, cvr$mean_depth), cor(rec, cvr$elev_m)))
  cat(sprintf("mean Ne over the kept range against callable fraction, heterozygosity held out: partial r = %+.2f\n",
              pr(cvr$callable_fraction, hgt, cvr$het)))
} else cat("the metadata lack", paste(setdiff(need, names(ind)), collapse = ", "),
           "so the spread correlations are not printed\n")
