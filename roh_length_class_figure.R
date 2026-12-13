# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# roh_length_class_figure.R. Splits runs of homozygosity of at least 100 kb into
# three length classes and draws the mean genome fraction in each class per
# group and the number of runs per individual, checking that the classes sum to
# the F_ROH column of the metadata.
#
# Inputs:  $OUT_DIR/figure_tables/metadata_individuals.csv,
#          $OUT_DIR/figure_tables/roh_runs.csv, and
#          $OUT_DIR/figure_tables/scaffold_key.csv
# Outputs: $OUT_DIR/figures/diversity/quino_roh_length.{pdf,jpg},
#          $OUT_DIR/figures/diversity/panels/quino_roh_{classes,counts}.{pdf,jpg},
#          $OUT_DIR/tables/quino_roh_length_classes.csv
# Usage:   Rscript roh_length_class_figure.R

### Where the inbreeding sits, by run length.
###
### The summary F_ROH in the diversity figure is one number per individual and
### does not show whether the autozygosity is in long runs, which mean recent
### common ancestry, or short ones, which mean sustained small population size
### over many generations. Recombination shortens runs each generation, so
### length dates the ancestry.
###
### Two panels:
###
###   a  The mean genome fraction in runs of each length class, per group, on a
###      log axis, since the classes differ by orders of magnitude.
###   b  The number of runs of 100 kb or more per individual.
###
### Runs are classified as 100 to 500 kb, 500 kb to 1 Mb, and above 1 Mb, as in
### the methods. Runs shorter than 100 kb are not ROH under the definition used
### for F_ROH (MacDonald et al. 2025a) and are dropped before classification,
### as are runs of quality below MINQUAL, the cutoff runs_of_homozygosity.sh
### applies. The F_ROH denominator is the length of the analyzed autosomes,
### read from scaffold_key.csv. The classes sum to the F_ROH column of the
### metadata, and the script stops if they do not, so this figure and Figure 2d
### use the same runs.

### Every path is built from the repository folder, which holds this script
### and figure_common.R, and from OUT_DIR, under which the tables collected by
### figure_data_tables.R are read and every figure and table is written.
script_dir <- function() {
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else getwd()
}
REPO     <- script_dir()
OUT_DIR  <- Sys.getenv("OUT_DIR",  file.path(REPO, "results"))

TABLE_DIR <- file.path(OUT_DIR, "figure_tables")
IND_CSV   <- file.path(TABLE_DIR, "metadata_individuals.csv")
RUNS_CSV  <- file.path(TABLE_DIR, "roh_runs.csv")
KEY_CSV   <- file.path(TABLE_DIR, "scaffold_key.csv")
FIG_DIR   <- file.path(OUT_DIR, "figures", "diversity")
PANEL_DIR <- file.path(FIG_DIR, "panels")
RES_DIR   <- file.path(OUT_DIR, "tables")

MINQUAL <- as.numeric(Sys.getenv("MINQUAL", "30"))   ### minimum run quality

GROUPS <- c("Riverside", "San Diego", "Riverside Low", "Riverside High")
MIN_ROH <- 1e5      ### minimum ROH length, bp
BREAKS <- c(1e5, 5e5, 1e6, Inf)
CLASS  <- c("100 to 500 kb", "500 kb to 1 Mb", "> 1 Mb")
### light for the short runs and dark for the long
FILL   <- c("#C9A227", "#B5651D", "#8C3B1E")

RAMP <- colorRampPalette(c("#C57B57", "#E0C097", "#A9B7C0", "#5B7C99"))
NCOL <- 100

for (f in c(IND_CSV, RUNS_CSV, KEY_CSV)) if (!file.exists(f)) stop("missing input: ", f)
dir.create(FIG_DIR,   showWarnings = FALSE, recursive = TRUE)
dir.create(PANEL_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(RES_DIR,   showWarnings = FALSE, recursive = TRUE)

### figure_common.R holds save_fig, which writes every figure as a PDF and a
### JPEG, and sits beside this script.
source(file.path(REPO, "figure_common.R"))


### Load and classify

ind <- read.csv(IND_CSV,  stringsAsFactors = FALSE)
run <- read.csv(RUNS_CSV, stringsAsFactors = FALSE)
key <- read.csv(KEY_CSV, stringsAsFactors = FALSE)
AUTOSOME_BP <- sum(key$length_bp[key$analyzed %in% c(TRUE, "TRUE")])
if (!AUTOSOME_BP) stop("no analyzed scaffolds in ", KEY_CSV)
ind$county <- ifelse(ind$county %in% c("SanDiego", "San Diego"), "San Diego", "Riverside")

members <- list(
  "Riverside"      = ind$sample[ind$county == "Riverside"],
  "San Diego"      = ind$sample[ind$county == "San Diego"],
  "Riverside Low"  = ind$sample[ind$county == "Riverside" & ind$elevation_group == "Low"],
  "Riverside High" = ind$sample[ind$county == "Riverside" & ind$elevation_group == "High"])
cat("group sizes:\n"); print(sapply(members, length))

run <- run[run$sample %in% ind$sample & run$length_bp >= MIN_ROH & run$quality >= MINQUAL, ]
run$class <- cut(run$length_bp, breaks = BREAKS, labels = CLASS, right = FALSE)
cat("\nROH (>= 100 kb) per length class, all individuals:\n"); print(table(run$class))

### genome fraction per individual per class, then the mean within each group
frac <- function(samples) {
  sapply(CLASS, function(cl) {
    per_ind <- sapply(samples, function(s)
      sum(run$length_bp[run$sample == s & run$class == cl]) / AUTOSOME_BP)
    mean(per_ind)
  })
}
M <- sapply(GROUPS, function(g) frac(members[[g]]))
froh <- sapply(ind$sample, function(s) sum(run$length_bp[run$sample == s])) / AUTOSOME_BP
if (max(abs(froh - ind$F_ROH)) > 1e-6)
  stop("runs >= 100 kb do not sum to the F_ROH column of the metadata; check MINQUAL")
rownames(M) <- CLASS

### runs of 100 kb or more per individual
count_runs <- function(samples)
  sapply(samples, function(s) sum(run$sample == s & run$length_bp >= 1e5))
NRUNS <- lapply(GROUPS, function(g) count_runs(members[[g]]))
names(NRUNS) <- GROUPS

cat("\nmean genome fraction in each class:\n"); print(round(M, 6))
cat("\nruns of 100 kb or more, mean per individual:\n")
print(round(sapply(NRUNS, mean), 2))


### Panels

### individuals colored by elevation, as in the other figures
elev_rng <- range(ind$elev_m)
pal      <- RAMP(NCOL)
pal_of   <- function(z) pal[pmax(1, pmin(NCOL, ceiling(
  (z - elev_rng[1]) / diff(elev_rng) * NCOL)))]

group_axis <- function(x) {
  axis(1, at = x, labels = FALSE)
  text(x, par("usr")[3] - 0.060 * diff(par("usr")[3:4]), labels = GROUPS,
       srt = 30, adj = 1, xpd = TRUE, cex = 1.5)
}

### Grouped bars on a log axis, not stacked. The classes can differ by orders
### of magnitude, so a stack would show one color and hide the others. Zero
### values cannot go on a log axis and are drawn at the axis floor instead.
panel_classes <- function(tag = "") {
  par(mar = c(6.0, 6.6, 2.0, 1.0), mgp = c(4.4, 0.9, 0), cex = 1)
  M2 <- M
  floor_v <- 10^floor(log10(min(M2[M2 > 0])))
  M2[M2 == 0] <- floor_v
  bp <- barplot(M2, beside = TRUE, col = FILL, border = "gray25", log = "y",
                names.arg = rep("", length(GROUPS)), axes = FALSE,
                ylim = c(floor_v, max(M) * 3),
                ylab = expression(paste("Genome in ROH (", italic(F)[ROH], ")")),
                cex.lab = 1.5)
  at <- 10^(floor(log10(floor_v)):ceiling(log10(max(M))))
  axis(2, at = at, labels = parse(text = paste0("10^", log10(at))), las = 1,
       cex.axis = 1.1)
  group_axis(colMeans(bp))
  legend("topleft", bty = "n", fill = FILL, border = "gray25", cex = 1.0,
         legend = CLASS, ncol = 2)
  u <- par("usr")
  text(u[1] + 0.02 * diff(u[1:2]), 10^(u[4] - 0.04 * diff(u[3:4])), tag,
       cex = 2.4, adj = c(0, 1))
}

### runs of 100 kb or more counted per individual, one point per individual
### and a bar at the group mean
panel_counts <- function(tag = "") {
  ### a fixed seed, so the jittered points fall in the same place in the
  ### combined figure, the stand-alone panel, and every run
  set.seed(1)
  par(mar = c(6.0, 6.6, 2.0, 1.0), mgp = c(4.4, 0.9, 0), cex = 1)
  x  <- seq_along(GROUPS)
  yr <- c(0, max(unlist(NRUNS)) * 1.18)
  plot(NA, xlim = c(0.5, length(GROUPS) + 0.5), ylim = yr, xaxt = "n", las = 1,
       bty = "l", xlab = "", ylab = "Runs >= 100 kb per individual",
       cex.lab = 1.5, cex.axis = 1.1)
  group_axis(x)
  for (i in x) {
    v <- NRUNS[[GROUPS[i]]]
    k <- match(names(v), ind$sample)
    points(jitter(rep(i, length(v)), amount = 0.13), v, pch = 21, cex = 1.65,
           lwd = 0.6, bg = pal_of(ind$elev_m[k]), col = "gray35")
    segments(i - 0.25, mean(v), i + 0.25, mean(v), lwd = 3, col = "gray20")
  }
  u <- par("usr")
  text(u[1] + 0.03 * diff(u[1:2]), u[4] - 0.05 * diff(u[3:4]), tag, cex = 2.4,
       adj = c(0, 1))
}

### The elevation color bar. Its label is drawn with mtext, which renders
### larger than cex.lab at the same value, so cex_lab is set below the panels'
### 1.5 to match their axis titles on the page.
color_bar <- function(cex_axis = 1.1, cex_lab = 1.15) {
  par(mar = c(6, 0.2, 3, 4.6), cex = 1)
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


### The figure

save_fig(file.path(FIG_DIR, "quino_roh_length"), 13.5, 6.0, function() {
  layout(matrix(c(1, 2, 3), nrow = 1), widths = c(1, 1, 0.22))
  panel_classes("a")
  panel_counts("b")
  color_bar()
  layout(1)
})

save_fig(file.path(PANEL_DIR, "quino_roh_classes"), 6.6, 5.4, function() panel_classes())
save_fig(file.path(PANEL_DIR, "quino_roh_counts"), 7.2, 5.4, function() {
  layout(matrix(c(1, 2), nrow = 1), widths = c(1, 0.22))
  panel_counts(); color_bar(cex_axis = 1.0, cex_lab = 1.05); layout(1)
})


### Numbers behind the figure

out <- data.frame(group = rep(GROUPS, each = length(CLASS)),
                  class = rep(CLASS, times = length(GROUPS)),
                  mean_F_ROH = as.vector(M),
                  stringsAsFactors = FALSE)
out$percent_of_total <- 100 * out$mean_F_ROH /
  rep(colSums(M), each = length(CLASS))
write.csv(out, file.path(RES_DIR, "quino_roh_length_classes.csv"), row.names = FALSE)

cat("\nGenome fraction by length class\n")
print(transform(out, mean_F_ROH = signif(mean_F_ROH, 4),
                percent_of_total = round(percent_of_total, 2)), row.names = FALSE)
cat("\nruns of 100 kb or more, per individual:\n")
for (g in GROUPS)
  cat(sprintf("  %-15s mean %.2f, range %d to %d, total %d\n", g,
              mean(NRUNS[[g]]), min(NRUNS[[g]]), max(NRUNS[[g]]), sum(NRUNS[[g]])))
cat(sprintf("\nruns of 500 kb or more, whole dataset: %d\n", sum(run$length_bp >= 5e5)))

cat("\nWrote figures to", FIG_DIR, "\n")
