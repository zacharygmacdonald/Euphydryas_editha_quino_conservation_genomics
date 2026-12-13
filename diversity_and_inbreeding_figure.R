### Author: Zachary G. MacDonald (zmacdona@ucr.edu)
### Claude (Anthropic) was used to standardize formatting and annotation across all scripts.

### Diversity and inbreeding in Quino, four groups, four panels.
###
### The groups are the two counties and, within Riverside, the two elevation
### bands. Elevation is nested inside Riverside on purpose: all 13
### high-elevation individuals are in Riverside, so a high against low
### comparison across the whole dataset would confound elevation with the
### county split. Comparing 13 high-elevation individuals with the 17
### low-elevation Riverside individuals holds county constant.
###
### Heterozygosity and F_ROH are measured on individuals, so every individual
### is drawn and nothing is drawn on top of them. Nucleotide diversity and
### Tajima's D are measured on groups, so each group is one bar: nucleotide
### diversity with its confidence interval, Tajima's D without.
###
### Heterozygosity is adjusted for sequencing depth. The genotype quality
### filter removes homozygous calls at low depth more often than heterozygous
### ones, so shallow genomes come out too heterozygous, and depth also tracks
### elevation because the high-elevation individuals were sequenced less
### deeply. Both correlations are printed below. The panel plots the residuals
### of heterozygosity on mean depth, shifted back to the observed mean so the
### axis keeps its units. Set ADJUST_DEPTH to FALSE to see the raw values; the
### raw group means are printed either way.
###
### F_ROH counts only runs of at least 100 kb and of quality at least MINQUAL,
### the cutoff runs_of_homozygosity.sh applies. Shorter runs mostly reflect
### background linkage rather than inbreeding, and their number tracks
### sequencing depth. It is calculated here from the run table, as the summed
### length of those runs over the length of the analysed autosomes, read from
### scaffold_key.csv, the same denominator as the ROH figure. This is the
### F_ROH column of the metadata, and the script stops if the two disagree, so
### the figure cannot be drawn with a different cutoff from the table.
###
### Confidence intervals differ between rows. For the per-individual panels
### they come from a bootstrap over localities rather than over individuals,
### since individuals from one locality are not independent. For the per-group
### panels they are the block bootstrap intervals computed by tajima_d_block_bootstrap.py and
### read from the table.
###
### Tajima's D depends on sample size, so the Riverside Low bar in that panel
### is the value from 13 individuals subsampled from its 17, which makes it
### comparable with Riverside High. Nucleotide diversity is unbiased whatever
### the sample size, so its panel uses the full group; both Riverside Low
### estimates are printed below.

### The folder holding the analysis tree that the paths below are relative to.
### Set QUINO_DATA to that folder, or run with it as the working directory.
DATA <- Sys.getenv("QUINO_DATA", ".")
setwd(DATA)

PAPER   <- "Euphydryas/quino/data/paper_data"
IND_CSV <- file.path(PAPER, "metadata_individuals.csv")
GRP_CSV <- file.path(PAPER, "diversity_by_group.csv")
RUNS_CSV <- file.path(PAPER, "roh_runs.csv")
KEY_CSV  <- file.path(PAPER, "scaffold_key.csv")
### every figure this script writes goes in its own subfolder, so the outputs
### of each script stay together
FIG_DIR <- "Euphydryas/quino/figures/diversity"
RES_DIR <- "Euphydryas/quino/results"

ADJUST_DEPTH <- TRUE     ### depth-adjust heterozygosity, see above
NBOOT        <- 2000     ### bootstrap replicates for the per-individual panels
MIN_ROH      <- 1e5      ### minimum run length counted in F_ROH, bp
MINQUAL      <- as.numeric(Sys.getenv("MINQUAL", "30"))   ### minimum run quality, as in runs_of_homozygosity.sh

### Everything is coloured by elevation on the same warm to cool ramp as the
### PCA figure, low warm and high cool, with one colour bar shared by the whole
### figure: individuals by their own elevation, and each group's estimate by
### the mean elevation of its members, so the group panels, which have no
### individual points, still carry the same information.
RAMP   <- colorRampPalette(c("#C57B57", "#E0C097", "#A9B7C0", "#5B7C99"))
NCOL   <- 100
GROUPS <- c("San Diego", "Riverside", "Riverside Low", "Riverside High")

for (f in c(IND_CSV, GRP_CSV, RUNS_CSV, KEY_CSV)) if (!file.exists(f)) stop("missing input: ", f)
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(RES_DIR, showWarnings = FALSE, recursive = TRUE)
set.seed(1)


################################################################################
### Load
################################################################################

ind <- read.csv(IND_CSV, stringsAsFactors = FALSE)
grp <- read.csv(GRP_CSV, stringsAsFactors = FALSE)
rl <- grp[grp$group == "Riverside Low" & grp$statistic == "pi", ]
if (nrow(rl)) cat(sprintf("Riverside Low nucleotide diversity: %s\n",
  paste(sprintf("%.5f at n = %d", rl$estimate, rl$n), collapse = ", ")))


### the two files write the county differently
ind$county <- ifelse(ind$county %in% c("SanDiego", "San Diego"), "San Diego", "Riverside")
stopifnot(nrow(ind) == 59, all(ind$county %in% c("Riverside", "San Diego")))

### the F_ROH denominator: the analysed autosomes
key <- read.csv(KEY_CSV, stringsAsFactors = FALSE)
AUTOSOME_BP <- sum(key$length_bp[key$analysed %in% c(TRUE, "TRUE")])
if (!AUTOSOME_BP) stop("no analysed scaffolds in ", KEY_CSV)
cat(sprintf("analysed autosome length: %s bp\n", formatC(AUTOSOME_BP, format = "d", big.mark = ",")))

### F_ROH from runs of at least MIN_ROH and quality at least MINQUAL, checked
### against the metadata column, which is written to six decimals
run <- read.csv(RUNS_CSV, stringsAsFactors = FALSE)
long <- run[run$length_bp >= MIN_ROH & run$quality >= MINQUAL, ]
froh <- sapply(ind$sample, function(s) sum(long$length_bp[long$sample == s])) / AUTOSOME_BP
if (max(abs(froh - ind$F_ROH)) > 1e-6)
  stop("F_ROH from the run table differs from the metadata column; check MINQUAL and MIN_ROH")
ind$F_ROH <- froh
cat(sprintf("runs >= %.0f kb: %d across %d individuals; mean F_ROH %.6f\n",
            MIN_ROH / 1e3, sum(long$sample %in% ind$sample),
            sum(ind$F_ROH > 0), mean(ind$F_ROH)))

### membership: an individual can belong to two groups, its county and, if it
### is in Riverside, its elevation band
members <- list(
  "San Diego"      = which(ind$county == "San Diego"),
  "Riverside"      = which(ind$county == "Riverside"),
  "Riverside Low"  = which(ind$county == "Riverside" & ind$elevation_group == "Low"),
  "Riverside High" = which(ind$county == "Riverside" & ind$elevation_group == "High"))
### colour for each individual, on the shared elevation ramp
elev_rng <- range(ind$elev_m)
pal      <- RAMP(NCOL)
ind$col  <- pal[cut(ind$elev_m, breaks = seq(elev_rng[1], elev_rng[2], length.out = NCOL + 1),
                    include.lowest = TRUE, labels = FALSE)]

### group colours: the mean elevation of each group on the same ramp
elev_col <- function(z) pal[pmax(1, pmin(NCOL, ceiling(
  (z - elev_rng[1]) / diff(elev_rng) * NCOL)))]
GCOL <- setNames(elev_col(sapply(members, function(k) mean(ind$elev_m[k]))), GROUPS)

cat("group sizes:\n"); print(sapply(members, length))
stopifnot(names(members) == GROUPS, sapply(members, length) == c(29, 30, 17, 13))


################################################################################
### Depth adjustment
################################################################################

fit_dep <- lm(het ~ mean_depth, data = ind)
ind$het_raw <- ind$het
ind$het_adj <- residuals(fit_dep) + mean(ind$het)
cat(sprintf("\nheterozygosity against mean depth: r = %+.3f, slope %.2e per x, p = %.4f\n",
            cor(ind$het, ind$mean_depth), coef(fit_dep)[2],
            summary(fit_dep)$coefficients[2, 4]))
cat(sprintf("mean depth against elevation: r = %+.3f\n", cor(ind$mean_depth, ind$elev_m)))
ind$het_use <- if (ADJUST_DEPTH) ind$het_adj else ind$het_raw

cat("\ngroup means, raw and depth-adjusted heterozygosity, and F_ROH:\n")
print(data.frame(group = GROUPS,
                 n        = sapply(members, length),
                 het_raw  = round(sapply(members, function(k) mean(ind$het_raw[k])), 5),
                 het_adj  = round(sapply(members, function(k) mean(ind$het_adj[k])), 5),
                 F_ROH    = signif(sapply(members, function(k) mean(ind$F_ROH[k])), 3),
                 depth    = round(sapply(members, function(k) mean(ind$mean_depth[k])), 1),
                 row.names = NULL))


################################################################################
### Bootstrap over localities, for the per-individual panels
###
### Localities are resampled with replacement and every individual from a drawn
### locality is taken, so the interval reflects that individuals from one
### locality are not independent.
################################################################################

boot_group <- function(k, v) {
  locs <- unique(ind$location_ID[k])
  if (length(locs) < 2) return(c(NA, NA))
  bs <- replicate(NBOOT, {
    dr <- sample(locs, length(locs), replace = TRUE)
    mean(v[unlist(lapply(dr, function(L) k[ind$location_ID[k] == L]))])
  })
  unname(quantile(bs, c(0.025, 0.975)))
}
ind_stat <- function(v) {
  do.call(rbind, lapply(GROUPS, function(g) {
    k  <- members[[g]]
    ci <- boot_group(k, v)
    data.frame(group = g, estimate = mean(v[k]), lower = ci[1], upper = ci[2],
               stringsAsFactors = FALSE)
  }))
}
het_tab  <- ind_stat(ind$het_use)
froh_tab <- ind_stat(ind$F_ROH)


################################################################################
### Group statistics
################################################################################

grp$group <- ifelse(grp$group %in% c("SanDiego", "San Diego"), "San Diego", grp$group)
get_stat <- function(s) {
  d <- grp[grp$statistic == s, ]
  out <- do.call(rbind, lapply(GROUPS, function(g) {
    r <- d[d$group == g & d$equal_n == FALSE, ]
    if (!nrow(r)) stop("no ", s, " for ", g)
    data.frame(group = g, estimate = r$estimate[1], lower = r$lower[1],
               upper = r$upper[1], equal_n = FALSE, stringsAsFactors = FALSE)
  }))
  eq <- d[d$equal_n == TRUE, ]
  if (nrow(eq))
    out <- rbind(out, data.frame(group = eq$group, estimate = eq$estimate,
                                 lower = eq$lower, upper = eq$upper, equal_n = TRUE,
                                 stringsAsFactors = FALSE))
  out
}
pi_tab <- get_stat("pi")
td_tab <- get_stat("tajima_d")


################################################################################
### Figure
###
### Every panel puts the same four groups in the same order on the x axis, so
### the eye moves down a column to compare statistics within a group and
### across a row to compare groups within a statistic. Group statistics are
### bars coloured by the mean elevation of the group. Nucleotide diversity
### uses a zoomed axis, since the differences between groups are small relative
### to the values, so its bars rise from the bottom of the panel; Tajima's D
### bars hang from zero.
################################################################################

### digits sets how many decimal places the y axis shows, chosen per panel so
### the labels are as short as the values allow. mult rescales a panel's values.
panel <- function(tab, ylab, indiv = NULL, zero_line = FALSE, tag = "",
                  mult = 1, digits = 3, use_equal_n = FALSE, show_est = TRUE,
                  bars = FALSE, show_ci = TRUE, from_zero = TRUE) {
  ### the per-individual tables carry no equal_n column, so give them one
  if (is.null(tab$equal_n)) tab$equal_n <- FALSE
  ### one point per group. Where use_equal_n is set, a group with an
  ### equal sample size estimate is shown by that estimate instead of the
  ### full-sample one, so every group in the panel is comparable.
  if (use_equal_n) tab <- tab[!(tab$group %in% tab$group[tab$equal_n %in% TRUE] &
                                  !(tab$equal_n %in% TRUE)), , drop = FALSE]
  else             tab <- tab[!(tab$equal_n %in% TRUE), , drop = FALSE]
  tab <- tab[match(GROUPS, tab$group), , drop = FALSE]
  if (anyNA(tab$estimate)) stop("a group is missing from a panel's table")
  tab$estimate <- tab$estimate * mult
  tab$lower    <- tab$lower    * mult
  tab$upper    <- tab$upper    * mult
  if (!is.null(indiv)) indiv <- indiv * mult
  x  <- seq_along(GROUPS)
  if (bars && from_zero) {
    ### bars start at zero, so zero is always in range; the top is padded to
    ### leave room for the panel letter, and a range that stops at zero is not
    ### padded below it, so the bars sit on the axis
    yv <- c(0, tab$estimate, if (show_ci) c(tab$lower, tab$upper))
    yr <- range(yv, na.rm = TRUE)
    yr <- yr + c(if (yr[1] < 0) -0.08 else 0, 0.22) * diff(yr)
  } else {
    yr <- range(c(tab$lower, tab$upper, tab$estimate, indiv), na.rm = TRUE)
    yr <- yr + c(-1, 1) * 0.10 * diff(yr)
  }
  
  par(mar = c(6.0, 6.8, 1.2, 1.0), mgp = c(4.4, 0.9, 0))
  plot(NA, xlim = c(0.5, length(GROUPS) + 0.5), ylim = yr, xaxt = "n", yaxt = "n",
       xlab = "", ylab = ylab, las = 1, cex.lab = 1.5,
       yaxs = if (bars && from_zero) "i" else "r")
  at <- axTicks(2)
  axis(2, at = at, labels = formatC(at, format = "f", digits = digits),
       las = 1, cex.axis = 1.1)
  axis(1, at = x, labels = FALSE)
  text(x, par("usr")[3] - 0.060 * diff(par("usr")[3:4]),
       labels = GROUPS, srt = 30, adj = 1, xpd = TRUE, cex = 1.5)
  if (zero_line) abline(h = 0, lty = 2, col = "grey55")
  u <- par("usr")
  text(u[1] + 0.03 * diff(u[1:2]), u[4] - 0.05 * diff(u[3:4]),
       tag, cex = 2.4, adj = c(0, 1))
  
  ### individuals behind the estimate, jittered so overlapping points show
  if (!is.null(indiv)) {
    for (i in x) {
      k <- members[[GROUPS[i]]]
      points(jitter(rep(i, length(k)), amount = 0.13), indiv[k],
             pch = 21, cex = 1.65, lwd = 0.6, bg = ind$col[k], col = "grey35")
    }
  }
  
  ### the per-individual panels show the individuals themselves, with no
  ### summary point on top of them
  if (bars) {
    ### bars rise from zero, or from the bottom of the panel when the axis
    ### is zoomed
    y0 <- if (from_zero) 0 else par("usr")[3]
    rect(x - 0.30, y0, x + 0.30, tab$estimate, col = GCOL[tab$group],
         border = "grey20", lwd = 1.1)
    if (from_zero) abline(h = 0, col = "grey20", lwd = 1.1)
    if (show_ci)
      arrows(x, tab$lower, x, tab$upper, angle = 90, code = 3, length = 0.07,
             lwd = 2.0, col = "grey20")
  } else if (show_est) {
    im <- match(tab$group, GROUPS)
    segments(im, tab$lower, im, tab$upper, lwd = 2.2, col = "grey25")
    points(im, tab$estimate, pch = 21, cex = 3.3, lwd = 1.1,
           bg = GCOL[tab$group], col = "grey20")
  }
  
}

### figure_common.R holds save_fig, which writes every figure as a PDF and a
### JPEG, and sits beside this script.
SCRIPT_DIR <- local({
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(sub("^--file=", "", a[1])) else "."
})
source(file.path(Sys.getenv("SCRIPT_DIR", SCRIPT_DIR), "figure_common.R"))

### Each panel is defined once and drawn twice: into the combined figure, and
### into its own file in figures/panels, for showing one at a time in a talk.
### tag is the panel letter in the combined figure and empty in the standalone
### files, where a lone panel has nothing to be lettered against
### the panels follow the order the results report them: heterozygosity, then
### nucleotide diversity, then Tajima's D, then inbreeding
draw <- list(
  a = function(tag = "") panel(het_tab,
                               if (ADJUST_DEPTH) "Heterozygosity (depth-adjusted)" else "Heterozygosity",
                               indiv = ind$het_use, tag = tag, digits = 4, show_est = FALSE),
  b = function(tag = "") panel(pi_tab,
                               expression(paste("Nucleotide diversity (", pi, ")")), tag = tag, digits = 4,
                               bars = TRUE, from_zero = FALSE),
  c = function(tag = "") panel(td_tab, "Tajima's D", tag = tag,
                               digits = 2, use_equal_n = TRUE, bars = TRUE, show_ci = FALSE),
  d = function(tag = "") panel(froh_tab,
                               expression(paste("Inbreeding coefficient (", italic(F)[ROH], ")")),
                               indiv = ind$F_ROH, tag = tag, digits = 4, show_est = FALSE))

### shared elevation colour bar, ticked every 200 m, as in the PCA figure.
### The bar occupies the middle half of the panel: the y range is drawn twice
### as tall as the elevation range, so the colours fill the centre and the
### bar stays vertically centred on the figure.
### The bar label is drawn with mtext and the panel titles with cex.lab, and
### mtext renders larger at the same number, so cex_lab here is set by what
### matches on the page rather than by the panels' 1.5.
colour_bar <- function(cex_axis = 1.1, cex_lab = 1.15) {
  par(mar = c(6, 0.2, 3, 4.6))
  bar_pad <- diff(elev_rng) / 2
  plot(NA, xlim = c(0, 1), ylim = elev_rng + c(-bar_pad, bar_pad), axes = FALSE,
       xlab = "", ylab = "", xaxs = "i", yaxs = "i")
  ys <- seq(elev_rng[1], elev_rng[2], length.out = NCOL + 1)
  rect(0, ys[-length(ys)], 0.42, ys[-1], col = pal, border = NA)
  ticks <- seq(ceiling(elev_rng[1] / 200) * 200, floor(elev_rng[2] / 200) * 200, by = 200)
  axis(4, at = ticks, las = 1, cex.axis = cex_axis, pos = 0.42, tcl = -0.3,
       lwd = 0, lwd.ticks = 0.9)
  mtext("Elevation (m)", side = 4, line = 3.2, cex = cex_lab)
}

### the combined figure
save_fig(file.path(FIG_DIR, "quino_diversity_panels"), 10.6, 8.5, function() {
  layout(matrix(c(1, 2, 5, 3, 4, 5), nrow = 2, byrow = TRUE), widths = c(1, 1, 0.20))
  for (nm in names(draw)) draw[[nm]](tag = nm)
  colour_bar()
  layout(1)
})

### one file per panel, for presentations
PANEL_DIR <- file.path(FIG_DIR, "panels")
dir.create(PANEL_DIR, showWarnings = FALSE, recursive = TRUE)
for (nm in names(draw)) {
  local({
    n <- nm
    save_fig(file.path(PANEL_DIR, paste0("quino_diversity_", n)), 6.6, 5.4, function() {
      layout(matrix(c(1, 2), nrow = 1), widths = c(1, 0.22))
      draw[[n]]()
      colour_bar(cex_axis = 1.0, cex_lab = 1.05)
      layout(1)
    })
  })
}


################################################################################
### Numbers behind the figure
################################################################################

out <- rbind(
  data.frame(statistic = if (ADJUST_DEPTH) "heterozygosity (depth-adjusted)" else "heterozygosity",
             het_tab,  equal_n = FALSE, stringsAsFactors = FALSE),
  data.frame(statistic = "F_ROH",       froh_tab, equal_n = FALSE, stringsAsFactors = FALSE),
  data.frame(statistic = "pi",          pi_tab,   stringsAsFactors = FALSE),
  data.frame(statistic = "tajima_d",    td_tab,   stringsAsFactors = FALSE))
write.csv(out, file.path(RES_DIR, "quino_diversity_panels.csv"), row.names = FALSE)

cat("\n=== values plotted ===\n")
print(transform(out, estimate = signif(estimate, 4), lower = signif(lower, 4),
                upper = signif(upper, 4)), row.names = FALSE)

cat("\nWrote", file.path(FIG_DIR, "quino_diversity_panels.pdf"), "\n")
cat("Wrote", file.path(RES_DIR, "quino_diversity_panels.csv"), "\n")