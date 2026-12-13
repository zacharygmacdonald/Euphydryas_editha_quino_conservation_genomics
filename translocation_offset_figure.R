# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# translocation_offset_figure.R. Draws histograms of the genomic offset between
# all pairs of sampled localities, stacked by pair type, with the eight
# documented translocations marked, for the unconditioned and conditioned RDA
# models.
#
# Inputs:  $OUT_DIR/paper_data/locality_pair_offsets.csv, $OUT_DIR/paper_data/translocation_offset.csv
# Outputs: $OUT_DIR/figures/translocation/quino_translocation_offset.{pdf,jpg}
# Usage:   Rscript translocation_offset_figure.R

### Where the documented translocations fall among the environmental
### differences already present between sampled localities.
###
### The histogram is the genomic offset between every pair of the 25 sampled
### localities, stacked by whether the two localities lie in the same county.
### Pairs within a county are populations already connected by gene flow, so
### their offsets show the environmental differences that natural gene flow
### spans. The eight translocations are drawn over it as vertical lines: the
### pairs within one region dashed, and the pair that crosses the county
### division solid.
###
### Offset for a translocation substitutes the recipient site's present
### environment for future climate, so it is on the same scale as the offset
### between two sampled localities. Two panels: the unconditioned RDA, then the
### RDA conditioned on the first three principal components, which is the
### model used for the climate offsets.

### Paths
### Every path is built from the repository folder, which holds this script
### and figure_common.R, and from OUT_DIR, under which the packaged paper_data
### are read and every figure and table is written.
script_dir <- function() {
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else getwd()
}
REPO     <- script_dir()
OUT_DIR  <- Sys.getenv("OUT_DIR",  file.path(REPO, "results"))

PAPER     <- file.path(OUT_DIR, "paper_data")
PAIR_CSV  <- file.path(PAPER, "locality_pair_offsets.csv")
TRANS_CSV <- file.path(PAPER, "translocation_offset.csv")
FIG_DIR   <- file.path(OUT_DIR, "figures", "translocation")

MODELS <- c(conditioned = "conditioned_PC1_3", unconditioned = "unconditioned")
NBREAK <- 30          ### histogram bins
YMAX   <- 40          ### y axis cap, shared by both panels
PANEL_TITLE <- c(unconditioned = "Unconditioned",
                 conditioned   = "Conditioned on PC1 to PC3")

### Pair types, darkest for the pairs that cross the county division, stacked
### in this order from the bottom.
TYPES <- c(within_SanDiego  = "Within San Diego Co.",
           within_Riverside = "Within Riverside Co.",
           between          = "Between counties")
FILL  <- c(within_SanDiego = "grey80", within_Riverside = "grey60", between = "grey35")
### Translocation pairs are drawn in two groups: those that cross the dividing
### line between the two regions, and those that stay within one. The labels
### appear in the legend and in the printed summary.
CROSS_COL   <- "#8C3B1E"          ### the pair that crosses between regions
WITHIN_COL    <- "#2C6FA8"          ### pairs within one region
CROSS_LAB  <- "Translocation between regions"
WITHIN_LAB <- "Translocations within a region"

### Text sizes. Every panel sets par(cex = 1), since a multi-panel layout
### otherwise shrinks all text below these sizes.
CEX_LAB  <- 1.6
CEX_AXIS <- 1.35
CEX_LEG  <- 1.25

for (f in c(PAIR_CSV, TRANS_CSV)) if (!file.exists(f)) stop("missing input: ", f)
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

### figure_common.R holds save_fig, which writes every figure as a PDF and a
### JPEG, and sits beside this script.
source(file.path(REPO, "figure_common.R"))


### Load

pr <- read.csv(PAIR_CSV,  stringsAsFactors = FALSE)
tr <- read.csv(TRANS_CSV, stringsAsFactors = FALSE)
tr <- tr[!is.na(tr$recipient) & !grepl("future climate", tr$recipient), ]

stopifnot(nrow(pr) == 300, all(pr$pair_type %in% names(TYPES)))
cat("locality pairs by type:\n"); print(table(pr$pair_type))
cat("translocations per model:\n"); print(table(tr$model))


### Panel

draw_hist <- function(model_key, tag = "", show_legend = FALSE) {
  col_off <- paste0("offset_", model_key)
  x  <- pr[[col_off]]
  tm <- tr[tr$model == MODELS[[model_key]], ]
  if (nrow(tm) != 8) stop("expected 8 translocations for ", model_key)
  
  brks <- seq(0, max(c(x, tm$offset)) * 1.02, length.out = NBREAK + 1)
  counts <- sapply(names(TYPES), function(t)
    hist(x[pr$pair_type == t], breaks = brks, plot = FALSE)$counts)
  ymax <- YMAX
  if (max(rowSums(counts)) > YMAX) warning("a bar in ", model_key, " exceeds YMAX")
  
  par(mar = c(5.4, 6.0, 3.2, 1.2), mgp = c(3.8, 0.9, 0), cex = 1, las = 1)
  plot(NA, xlim = range(brks), ylim = c(0, ymax), xaxs = "i", yaxs = "i",
       xlab = "Genomic offset", ylab = "Pairs of sampled localities",
       cex.lab = CEX_LAB, cex.axis = CEX_AXIS, bty = "l")
  mtext(PANEL_TITLE[[model_key]], side = 3, line = 1.0, cex = CEX_LAB)
  mtext(tag, side = 3, line = 1.0, adj = 0, at = par("usr")[1] - 0.12 * diff(par("usr")[1:2]),
        cex = 2.0, font = 2)
  
  ### stacked bars
  base <- rep(0, NBREAK)
  for (t in names(TYPES)) {
    rect(brks[-length(brks)], base, brks[-1], base + counts[, t],
         col = FILL[t], border = "white", lwd = 0.6)
    base <- base + counts[, t]
  }
  
  ### Translocations, split by whether the pair crosses the dividing line that
  ### separates the two regions, as recorded in the table's
  ### crosses_county_line column.
  cross  <- tm[isTRUE_col(tm$crosses_county_line), ]
  within <- tm[!isTRUE_col(tm$crosses_county_line), ]
  if (!nrow(cross) || !nrow(within))
    stop("the translocation table has no pair on one side of the split")
  ltop <- max(rowSums(counts)) * 1.08
  segments(within$offset, 0, within$offset, ltop, col = WITHIN_COL, lwd = 2, lty = 2)
  segments(cross$offset,  0, cross$offset,  ltop, col = CROSS_COL, lwd = 3.5)
  
  if (show_legend) draw_legend()
}

### Legend with boxes and lines centered on one vertical axis. legend() offsets
### fill boxes from line segments when both are used, so the text and spacing
### come from legend() and the symbols are drawn here.
draw_legend <- function() {
  SEG <- 1.6; XSP <- 0.8
  lg <- legend("topright", bty = "n", cex = CEX_LEG, lty = 0, seg.len = SEG,
               legend = c(TYPES, CROSS_LAB, WITHIN_LAB),
               x.intersp = XSP, inset = c(0, 0.02))
  xchar <- CEX_LEG * xinch(par("cin")[1])
  ychar <- CEX_LEG * yinch(par("cin")[2])
  xc <- lg$text$x[1] - (XSP + SEG / 2) * xchar     ### center of every symbol
  y  <- lg$text$y
  hw <- 0.45 * xchar; hh <- 0.30 * ychar          ### half-width, half-height of boxes
  rect(xc - hw, y[1:3] - hh, xc + hw, y[1:3] + hh, col = FILL, border = "grey30")
  sl <- 0.5 * SEG * xchar
  segments(xc - sl, y[4], xc + sl, y[4], col = CROSS_COL, lwd = 3.5)
  segments(xc - sl, y[5], xc + sl, y[5], col = WITHIN_COL,  lwd = 2, lty = 2)
}

### A logical column read back from CSV may arrive as text.
isTRUE_col <- function(v) !is.na(v) & tolower(as.character(v)) %in% c("true", "1")

### Numbers behind each panel, printed once per model
summarize_model <- function(model_key) {
  x      <- pr[[paste0("offset_", model_key)]]
  tm     <- tr[tr$model == MODELS[[model_key]], ]
  cross  <- tm[isTRUE_col(tm$crosses_county_line), ]
  within <- tm[!isTRUE_col(tm$crosses_county_line), ]
  cat(sprintf("\n=== %s ===\n", model_key))
  for (t in names(TYPES)) {
    v <- x[pr$pair_type == t]
    cat(sprintf("%-22s n %3d  median %.3f  max %.3f  | crossing pair at %5.1f%%\n",
                TYPES[t], length(v), median(v), max(v),
                100 * mean(v <= cross$offset[1])))
  }
  cat(sprintf("%s %.3f; %s %.3f to %.3f\n", CROSS_LAB, cross$offset[1],
              WITHIN_LAB, min(within$offset), max(within$offset)))
}


### Figures

### unconditioned first; the legend only on the right panel
save_fig(file.path(FIG_DIR, "quino_translocation_offset"), 17, 6.6, function() {
  par(mfrow = c(1, 2))
  draw_hist("unconditioned", tag = "d")
  draw_hist("conditioned",   tag = "e", show_legend = TRUE)
  par(mfrow = c(1, 1))
})

for (m in c("unconditioned", "conditioned")) summarize_model(m)

cat("\nWrote figures to", FIG_DIR, "\n")