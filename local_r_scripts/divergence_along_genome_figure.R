### List of required packages
required.pkg <- c()
if (length(required.pkg)) lapply(required.pkg, library, character.only = TRUE)

### Set wd
### The folder holding the analysis tree that the paths below are relative to.
### Set QUINO_DATA to that folder, or run with it as the working directory.
DATA <- Sys.getenv("QUINO_DATA", ".")
setwd(DATA)

### Differentiation along the genome, for the two contrasts that matter: the two
### counties, and high against low elevation within Riverside. Rows are the
### contrasts and columns are F_ST then d_XY, so reading down a column compares
### the contrasts on one statistic and reading across a row compares the two
### statistics for one contrast.
###
### F_ST and d_XY answer different questions and disagree for informative
### reasons. F_ST is relative: it compares variation between groups with
### variation within them, so it rises where diversity within groups is low even
### if the groups are not far apart in absolute terms. d_XY is absolute: it is
### the proportion of sites at which two sequences drawn from different groups
### differ, and does not depend on within-group diversity. A peak in F_ST with no
### peak in d_XY is the signature of reduced diversity within groups rather than
### of divergence between them.
###
### Window values are recomputed from their components rather than read from the
### avg_ columns, for the same reason genome-wide values are summed rather than
### averaged: F_ST as a/(a+b+c) from the summed Weir and Cockerham components,
### and d_XY as differences over comparisons. Windows below a minimum of callable
### sites, or of SNPs for F_ST, are dropped, since a window with a handful of
### sites returns an extreme value with no information behind it.

### Paths
PAPER     <- "Euphydryas/quino/data/paper_data"
KEY_CSV   <- file.path(PAPER, "scaffold_key.csv")
FIG_DIR   <- "Euphydryas/quino/figures/divergence"
PANEL_DIR <- file.path(FIG_DIR, "panels")

WINDOW   <- "10kb"      ### "10kb" or "20kb"
MIN_SITES <- 1000       ### callable sites a window needs for d_XY
MIN_SNPS  <- 10         ### SNPs a window needs for F_ST

### the two contrasts, named as the files name them
### counties written as the rest of the paper writes them
CONTRASTS <- list(
  list(key = "county",         label = "Riverside vs San Diego Co."),
  list(key = "riverside_elev", label = "High vs low elevation, Riverside Co."))

BAND <- c("grey35", "grey65")    ### alternating chromosomes
HIGH <- "#8C3B1E"                ### the genome-wide line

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
panel <- function(mar = c(4.6, 5.4, 2.4, 1.2), mgp = c(3.4, 0.7, 0)) {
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



################### Scaffold order and cumulative positions ###################

key <- read.csv(KEY_CSV, stringsAsFactors = FALSE)
key <- key[key$analysed %in% c(TRUE, "TRUE"), ]
key <- key[order(key$rank_by_length), ]
key$offset <- c(0, cumsum(as.numeric(key$length_bp))[-nrow(key)])
key$mid    <- key$offset + key$length_bp / 2
key$band   <- BAND[1 + seq_len(nrow(key)) %% 2]
GENOME <- sum(as.numeric(key$length_bp))
cat("chromosomes:", nrow(key), "| genome:", format(GENOME, big.mark = ","), "bp\n")


################### Load and recompute the windows ############################

read_stat <- function(contrast, stat) {
  f <- file.path(PAPER, sprintf("pixy_%s_%s_%s.csv", contrast, WINDOW, stat))
  if (!file.exists(f)) stop("missing input: ", f)
  d <- read.csv(f, stringsAsFactors = FALSE)
  d <- d[d$chromosome %in% key$accession, ]
  
  if (stat == "fst") {
    ### the sum of the components, not the mean of per-window ratios
    ### Weir and Cockerham estimates go negative when the between-group
    ### component is smaller than sampling noise, which is an estimate of zero
    ### differentiation rather than a meaningful negative value. They are set to
    ### zero rather than dropped, since dropping them would leave only the upper
    ### tail and raise the apparent genome-wide level.
    den <- d$wc_fst_a + d$wc_fst_b + d$wc_fst_c
    d$value <- ifelse(den > 0 & d$no_snps >= MIN_SNPS, d$wc_fst_a / den, NA)
    d$value <- pmax(d$value, 0)
  } else {
    d$value <- ifelse(d$count_comparisons > 0 & d$no_sites >= MIN_SITES,
                      d$count_diffs / d$count_comparisons, NA)
  }
  d <- d[!is.na(d$value), ]
  i <- match(d$chromosome, key$accession)
  d$x    <- key$offset[i] + (d$window_pos_1 + d$window_pos_2) / 2
  d$col  <- key$band[i]
  d
}


### the statistic set as an expression, so titles and axis labels are typeset
### the same way the manuscript writes them rather than as plain letters
stat_expr <- function(stat) if (stat == "fst") expression(italic(F)["ST"]) else
  expression(italic(d)["XY"])
stat_title <- function(label, stat)
  if (stat == "fst") bquote(.(label) * ", " * italic(F)["ST"]) else
    bquote(.(label) * ", " * italic(d)["XY"])
stat_lab <- function(stat) if (stat == "fst") "FST" else "dXY"   ### for messages

### the genome-wide value, from summed components across every retained window
genome_value <- function(d, stat) {
  if (stat == "fst") sum(d$wc_fst_a) / sum(d$wc_fst_a + d$wc_fst_b + d$wc_fst_c)
  else               sum(d$count_diffs) / sum(d$count_comparisons)
}

DAT <- list()
for (cn in CONTRASTS) for (st in c("fst", "dxy")) {
  d <- read_stat(cn$key, st)
  DAT[[paste(cn$key, st)]] <- d
  cat(sprintf("%-16s %-4s %6d windows retained, genome-wide %.5f\n",
              cn$key, st, nrow(d), genome_value(d, st)))
}


################### Panels ####################################################

manhattan <- function(d, stat, label, cex_lab = CEX_LAB, cex_axis = CEX_AXIS,
                      show_chr = TRUE) {
  gw <- genome_value(d, stat)
  ax <- nice_axis(c(0, quantile(d$value, 0.9995, na.rm = TRUE)))
  yl <- ax$lim
  ### R shrinks par("cex") to 0.66 inside a multi-panel layout, so every size
  ### set below would be multiplied by that in the combined figure and not in
  ### the standalone panels. Fixing it at 1 makes the sizes mean what they say.
  panel(c(if (show_chr) 4.4 else 2.2, 5.6, 2.2, 3.6), c(3.6, 0.7, 0))
  plot(NA, xlim = c(0, GENOME), ylim = yl, xaxt = "n", las = 1, bty = "l",
       xlab = "", ylab = stat_expr(stat),
       cex.lab = cex_lab, cex.axis = cex_axis)
  points(d$x, pmin(d$value, yl[2]), pch = 16, cex = 0.30,
         col = adjustcolor(d$col, 0.65))
  abline(h = gw, lwd = 2, col = HIGH)
  ### the genome-wide value in the right margin, clear of the line it labels
  mtext(sprintf("%.4f", gw), side = 4, at = gw, las = 1, line = 0.3 * MARF,
        col = HIGH, cex = CEX_AXIS * 0.9)
  if (show_chr) {
    ### every second chromosome labelled, so the numbers do not collide
    lab <- seq_len(nrow(key)) %% 2 == 1
    axis(1, at = key$mid[lab], labels = sub("^chr", "", key$chr_label[lab]),
         tick = FALSE, cex.axis = CEX_AXIS * 0.85, line = -0.4)
    mtext("Chromosome", side = 1, line = 2.8 * MARF, cex = CEX_LAB)
  } else {
    axis(1, at = key$mid, labels = FALSE, tick = FALSE)
  }
  mtext(label, side = 3, line = 0.4 * MARF, adj = 0, cex = CEX_TITLE)   ### an expression
}


################### The figure ################################################

save_fig(file.path(FIG_DIR, sprintf("quino_divergence_manhattan_%s", WINDOW)),
         16.5, 9.4, function() {
           layout(matrix(1:4, nrow = 2, byrow = TRUE))
           for (i in seq_along(CONTRASTS)) {
             cn <- CONTRASTS[[i]]
             for (st in c("fst", "dxy"))
               manhattan(DAT[[paste(cn$key, st)]], st,
                         stat_title(cn$label, st),
                         show_chr = i == length(CONTRASTS))
           }
           layout(1)
         })

for (cn in CONTRASTS) for (st in c("fst", "dxy")) {
  local({
    k <- cn$key; lb <- cn$label; s <- st
    save_fig(file.path(PANEL_DIR, sprintf("quino_%s_%s_%s", k, s, WINDOW)),
             10.5, 4.9,
             function() manhattan(DAT[[paste(k, s)]], s, stat_title(lb, s)))
  })
}


################### Numbers behind the figure #################################

cat("\n=== genome-wide values, summed components ===\n")
for (cn in CONTRASTS) for (st in c("fst", "dxy"))
  cat(sprintf("%-34s %-4s %.5f\n", cn$label, stat_lab(st),
              genome_value(DAT[[paste(cn$key, st)]], st)))

### the most differentiated windows in each contrast, which is what a reader
### will ask about when they see a peak
cat("\n=== top ten windows by F_ST ===\n")
for (cn in CONTRASTS) {
  d <- DAT[[paste(cn$key, "fst")]]
  t10 <- d[order(-d$value), ][1:10, ]
  t10$chr <- key$chr_label[match(t10$chromosome, key$accession)]
  cat("\n", cn$label, "\n", sep = "")
  print(data.frame(chr = t10$chr, start = t10$window_pos_1, end = t10$window_pos_2,
                   fst = round(t10$value, 3), snps = t10$no_snps), row.names = FALSE)
}

cat("\nWrote figures to", FIG_DIR, "\n")