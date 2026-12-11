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

### Effective population size through time, from PSMC run on 25 Quino genomes,
### one per sampled locality. Each line is one genome: PSMC reads the spacing of
### heterozygous sites along a single diploid genome, so 25 independent lines
### agreeing is the evidence.
###
### TRIMMING. Intervals are kept from k = 4 to k = 47 and dropped either side.
### The cut is set by the number of recombination events behind each interval,
### which is the information the estimate rests on: every genome holds more
### than 4,000 events in every retained interval, while at k = 3 the weakest
### genome falls to 101 and beyond k = 47 the counts collapse toward zero. The
### cut also falls on parameter-block boundaries, since PSMC was run with
### -p 4+25*2+4+6: the 64 intervals carry only 28 free parameters, consecutive
### intervals share an estimate, and cutting inside a block would plot half of
### one. That range is about 48,000 to 4.8 million generations.
###
### What trimming removes is not conservatism but two artefacts. The first
### block, k 0 to 3, is one parameter fitted from a few hundred events and sits
### at 5.7 million, four times what nucleotide diversity implies; left in, it
### dominates the axis and reads as an ancient explosion. The ancient tail,
### k 54 onward, is two parameters spanning ten intervals with almost no events
### and draws as a flat plateau that is an absence of data, not a stable
### population.
###
### STEPS, NOT LINES. The curve is a step function over parameter blocks, so it
### is drawn with type = "s"; a smooth line through 64 points would imply
### resolution that does not exist.
###
### THE RECENT EDGE, k 4 AND 5. That block passes the event threshold, every
### genome holding more than 4,300 events there, but it does not behave like
### the rest of the curve: its spread between genomes is nine times the median
### of the retained range, CV 0.443 against 0.048. It is therefore drawn as a
### dotted continuation of each genome's line, and the medians and bands are
### computed from k 6 onward, so the band does not flare for reasons that are
### not demographic.
###
### WHAT THE SPREAD BETWEEN GENOMES IS. Mostly heterozygosity. A genome's size
### at the recent edge tracks its own heterozygosity at r = 0.90, which follows
### from how PSMC sets its scale: N0 = theta / (4 mu) / bin, with theta fitted
### from that genome. The fan is largely a restatement of per-individual
### heterozygosity, which is reported separately, not 25 independent estimates
### of population size that happen to disagree. It is not coverage, since
### heterozygosity and depth are unrelated here (r = -0.02), and it is not
### elevation (r = -0.02). The height of a whole curve does track callable span
### after heterozygosity is held out (r = 0.81), which is technical and belongs
### in the methods.
###
### GENERATION TIME. Euphydryas editha is univoltine, but larvae can hold in
### diapause a further year or two, so the main figure uses one year per
### generation and the supplement two.

### Paths
PAPER     <- "Euphydryas/quino/data/paper_data"
PSMC_CSV  <- file.path(PAPER, "psmc_trajectories.csv")
FIT_CSV   <- file.path(PAPER, "psmc_fitted.csv")
IND_CSV   <- file.path(PAPER, "metadata_individuals.csv")
FIG_DIR   <- "Euphydryas/quino/figures/psmc"
PANEL_DIR <- file.path(FIG_DIR, "panels")

R_MAIN   <- 10              ### -r 10 is the main result, -r 20 supplementary
K_KEEP   <- c(4, 47)        ### interval indices retained, see above
K_BAND   <- c(6, 47)        ### the range the medians and bands are computed on
GEN_MAIN <- 1               ### years per generation, main text
GEN_SUPP <- 2               ### years per generation, supplement
GROUP_BY <- "elevation"     ### "elevation" or "county"

### Genomes are coloured by the elevation of their locality, on the same warm
### to cool ramp as every other figure, so a locality keeps one colour across
### the paper. Group medians are drawn in the colour of each group's mean
### elevation, which puts them on the same scale rather than introducing a
### second one.
RAMP <- colorRampPalette(c("#C57B57", "#E0C097", "#A9B7C0", "#5B7C99"))
NCOL <- 100
GLAB <- c("Riverside" = "Riverside County", "San Diego" = "San Diego County",
          "Low" = "Low elevation", "High" = "High elevation")

for (f in c(PSMC_CSV, IND_CSV)) if (!file.exists(f)) stop("missing input: ", f)
dir.create(FIG_DIR,   showWarnings = FALSE, recursive = TRUE)
dir.create(PANEL_DIR, showWarnings = FALSE, recursive = TRUE)

### figure_common.R holds save_fig, which writes every figure as a PDF and a
### JPEG, and sits beside this script.
SCRIPT_DIR <- local({
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(sub("^--file=", "", a[1])) else "local_r_scripts"
})
source(file.path(Sys.getenv("SCRIPT_DIR", SCRIPT_DIR), "figure_common.R"))


################### Load, group and trim #####################################

ps  <- read.csv(PSMC_CSV, stringsAsFactors = FALSE)
ind <- read.csv(IND_CSV,  stringsAsFactors = FALSE)
if ("location_ID.x" %in% names(ind)) names(ind)[names(ind) == "location_ID.x"] <- "location_ID"
ind$county <- ifelse(ind$county %in% c("SanDiego", "San Diego"), "San Diego", "Riverside")

ps$group <- if (GROUP_BY == "county") ind$county[match(ps$sample, ind$sample)] else
  ind$elevation_group[match(ps$sample, ind$sample)]
if (anyNA(ps$group)) stop("samples missing from the metadata: ",
                          paste(unique(ps$sample[is.na(ps$group)]), collapse = ", "))

### elevation, and its colour, per genome
ps$elev <- ind$elev_m[match(ps$sample, ind$sample)]
ELEV_RNG <- range(ind$elev_m)
PAL      <- RAMP(NCOL)
elev_col <- function(z) PAL[pmax(1, pmin(NCOL, ceiling((z - ELEV_RNG[1]) /
                                                         diff(ELEV_RNG) * NCOL)))]
ps$col <- elev_col(ps$elev)

### one -r setting at a time, and only the supported intervals
trim <- function(d, r) d[d$r == r & d$k >= K_KEEP[1] & d$k <= K_KEEP[2], ]
main <- trim(ps, R_MAIN)
supp <- trim(ps, setdiff(unique(ps$r), R_MAIN)[1])

cat(sprintf("at -r %g: %d genomes, k %d to %d, %s to %s generations\n",
            R_MAIN, length(unique(main$sample)), K_KEEP[1], K_KEEP[2],
            formatC(min(main$generations), format = "d", big.mark = ","),
            formatC(max(main$generations), format = "d", big.mark = ",")))
if ("recomb" %in% names(main))
  cat(sprintf("fewest recombination events behind any retained interval: %s\n",
              formatC(min(main$recomb), format = "d", big.mark = ",")))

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


################### Axes #####################################################

### Ticks fall on round numbers, 1, 2 and 5 times each power of ten, keeping
### those inside the range being drawn. Spacing them evenly in log space gave
### values like 130,000 and 430 kyr, which are correct and unreadable; decades
### alone gave one or two labels, since these curves span less than one decade
### in size. If the round values leave fewer than three labels, the halves are
### added as well.
nice_set <- function(lim, mult = c(1, 2, 5)) {
  dec <- 10^(floor(log10(lim[1])) : ceiling(log10(lim[2])))
  sort(unique(as.vector(outer(mult, dec))))
}

### The axis runs from one round tick to another, so the ticks span it with no
### gap at either end, rather than the data range being used as the limits and
### the ticks falling wherever they may.
nice_lim <- function(lim, mult = c(1, 2, 5)) {
  tk <- nice_set(lim, mult)
  c(max(tk[tk <= lim[1]]), min(tk[tk >= lim[2]]))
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
  ### sizes run to millions, so the axis is labelled in millions rather than
  ### in seven-digit numbers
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


################### The figure ###############################################

draw_psmc <- function(d, gen_time = GEN_MAIN, show = c("individuals", "bands"),
                      legend_pos = "topright", cex_axis = 1.0, cex_lab = 1.15,
                      cex_leg = 0.95) {
  d$years <- d$generations * gen_time
  xlim <- nice_range(range(d$years))
  ylim <- nice_range(range(d$Ne))
  grp  <- names(GLAB)[names(GLAB) %in% unique(d$group)]
  gcol <- sapply(grp, function(g) elev_col(mean(d$elev[d$group == g])))
  ### medians and bands come from the stable part of the retained range only
  bd   <- if ("bands" %in% show)
    bands(d[d$k >= K_BAND[1] & d$k <= K_BAND[2], ], xlim) else NULL
  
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
      ### the stable part solid, the unstable recent block dotted
      lines(x$years[x$k >= K_BAND[1]], x$Ne[x$k >= K_BAND[1]], type = "s",
            lwd = 1.3, col = adjustcolor(x$col[1], a))
      lines(x$years[x$k <= K_BAND[1]], x$Ne[x$k <= K_BAND[1]], type = "s",
            lwd = 1.3, lty = 3, col = adjustcolor(x$col[1], a))
    }
  
  if (!is.null(bd))
    for (g in grp) if (!is.null(bd[[g]]))
      lines(bd[[g]]$x, bd[[g]]$mid, type = "s", lwd = 3.2, col = gcol[g])
  
  ### only the two median lines are named here; the elevation scale is the
  ### colour bar to the right of the panel
  if (!identical(legend_pos, "n"))
    legend(legend_pos, lwd = 3.0, col = gcol[grp], legend = paste(GLAB[grp], "median"),
           bty = "n", cex = cex_leg)
}

### The elevation colour bar sits in its own column to the right of the panel,
### exactly as in the PCA figure, so it never lands on the curves and the two
### figures carry the same scale in the same place.
colour_bar <- function(cex_axis = 1.2, cex_lab = 1.15) {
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
  colour_bar()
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

### panels for talks
save_fig(file.path(PANEL_DIR, "quino_psmc_individuals"), 9.4, 6.0,
         function() with_bar(function() draw_psmc(main, GEN_MAIN, show = "individuals")))
save_fig(file.path(PANEL_DIR, "quino_psmc_bands"), 9.4, 6.0,
         function() with_bar(function() draw_psmc(main, GEN_MAIN, show = "bands")))


################### Numbers behind the figure ################################

cat("\n=== by group, retained intervals only ===\n")
print(do.call(rbind, lapply(split(main, main$group), function(d)
  data.frame(group = d$group[1], genomes = length(unique(d$sample)),
             Ne_min = round(min(d$Ne)), Ne_median = round(median(d$Ne)),
             Ne_max = round(max(d$Ne))))), row.names = FALSE)

### the decline, measured at matched intervals across genomes rather than at
### each genome's own extremes, which would compare different intervals
med_k <- do.call(rbind, lapply(split(main, main$k), function(d)
  data.frame(k = d$k[1], generations = median(d$generations),
             Ne = median(d$Ne))))
hi <- med_k[which.max(med_k$Ne), ]; lo <- med_k[med_k$k == K_KEEP[1], ]
cat(sprintf("\nmedian Ne peaks at %s around %s generations and falls to %s by %s generations, %.0f%% of the peak\n",
            formatC(hi$Ne, format = "d", big.mark = ","),
            formatC(hi$generations, format = "d", big.mark = ","),
            formatC(lo$Ne, format = "d", big.mark = ","),
            formatC(lo$generations, format = "d", big.mark = ","),
            100 * lo$Ne / hi$Ne))

cat("\nWrote figures to", FIG_DIR, "\n")