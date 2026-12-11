### List of required packages
required.pkg <- c()
if (length(required.pkg)) lapply(required.pkg, library, character.only = TRUE)

### Set wd
### The folder holding the analysis tree that the paths below are relative to.
### Set QUINO_DATA to that folder, or run with it as the working directory.
DATA <- Sys.getenv("QUINO_DATA", ".")
setwd(DATA)

### Where the documented translocations fall among the environmental
### differences already present between sampled localities.
###
### The histogram is the genomic offset between every pair of the 25 sampled
### localities, stacked by whether the two localities lie in the same county.
### Pairs within a county are populations already connected by gene flow, so
### their offsets show the environmental differences that natural gene flow
### spans. The eight translocations are drawn over it as vertical lines: the
### seven from McMillan dashed, and Anza to Hidden Valley, the only one to
### cross the county division, solid and labelled.
###
### Offset for a translocation substitutes the recipient site's present
### environment for future climate, so it is on the same scale as the offset
### between two sampled localities. The main figure uses the RDA conditioned on
### the first three principal components, the model used for the climate
### offsets. Both are drawn in one two-panel figure, unconditioned first.

### Paths
PAPER     <- "Euphydryas/quino/data/paper_data"
PAIR_CSV  <- file.path(PAPER, "locality_pair_offsets.csv")
TRANS_CSV <- file.path(PAPER, "translocation_offset.csv")
FIG_DIR   <- "Euphydryas/quino/figures/translocation"

MODELS <- c(conditioned = "conditioned_PC1_3", unconditioned = "unconditioned")
NBREAK <- 30          ### histogram bins
YMAX   <- 40          ### y axis cap, shared by both panels
PANEL_TITLE <- c(unconditioned = "Unconditioned",
                 conditioned   = "Conditioned on PC1 to PC3")

### Pair types, darkest for the pairs that cross the county division
### San Diego first, as in every other figure; stacked in this order from the bottom
TYPES <- c(within_SanDiego  = "Within San Diego Co.",
           within_Riverside = "Within Riverside Co.",
           between          = "Between counties")
FILL  <- c(within_SanDiego = "grey80", within_Riverside = "grey60", between = "grey35")
ANZA_COL <- "#8C3B1E"
MCM_COL  <- "#2C6FA8"

### Text sizes. Every panel sets par(cex = 1), since layout() otherwise shrinks
### it and the sizes below would not mean what they say.
CEX_LAB  <- 1.6
CEX_AXIS <- 1.35
CEX_LEG  <- 1.25

for (f in c(PAIR_CSV, TRANS_CSV)) if (!file.exists(f)) stop("missing input: ", f)
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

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


################### Load ######################################################

pr <- read.csv(PAIR_CSV,  stringsAsFactors = FALSE)
tr <- read.csv(TRANS_CSV, stringsAsFactors = FALSE)
tr <- tr[!is.na(tr$recipient) & !grepl("future climate", tr$recipient), ]

stopifnot(nrow(pr) == 300, all(pr$pair_type %in% names(TYPES)))
cat("locality pairs by type:\n"); print(table(pr$pair_type))
cat("translocations per model:\n"); print(table(tr$model))


################### Panel #####################################################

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
  
  ### translocations
  mcm  <- tm[grepl("McMill", tm$source_site), ]   ### matches McMillan or McMillian
  anza <- tm[grepl("Anza", tm$source_site), ]
  if (nrow(mcm) != 7 || nrow(anza) != 1) stop("expected 7 McMillian and 1 Anza translocation")
  ltop <- max(rowSums(counts)) * 1.08
  segments(mcm$offset, 0, mcm$offset, ltop, col = MCM_COL, lwd = 2, lty = 2)
  segments(anza$offset, 0, anza$offset, ltop, col = ANZA_COL, lwd = 3.5)
  
  if (show_legend) draw_legend()
}

### Legend with boxes and lines centred on one vertical axis. legend() offsets
### fill boxes from line segments when both are used, so the text and spacing
### come from legend() and the symbols are drawn here.
draw_legend <- function() {
  SEG <- 1.6; XSP <- 0.8
  lg <- legend("topright", bty = "n", cex = CEX_LEG, lty = 0, seg.len = SEG,
               legend = c(TYPES, "Anza to Hidden Valley", "McMillian translocations"),
               x.intersp = XSP, inset = c(0, 0.02))
  xchar <- CEX_LEG * xinch(par("cin")[1])
  ychar <- CEX_LEG * yinch(par("cin")[2])
  xc <- lg$text$x[1] - (XSP + SEG / 2) * xchar     ### centre of every symbol
  y  <- lg$text$y
  hw <- 0.45 * xchar; hh <- 0.30 * ychar          ### half-width, half-height of boxes
  rect(xc - hw, y[1:3] - hh, xc + hw, y[1:3] + hh, col = FILL, border = "grey30")
  sl <- 0.5 * SEG * xchar
  segments(xc - sl, y[4], xc + sl, y[4], col = ANZA_COL, lwd = 3.5)
  segments(xc - sl, y[5], xc + sl, y[5], col = MCM_COL,  lwd = 2, lty = 2)
}

### Numbers behind each panel, printed once per model
summarise_model <- function(model_key) {
  x    <- pr[[paste0("offset_", model_key)]]
  tm   <- tr[tr$model == MODELS[[model_key]], ]
  mcm  <- tm[grepl("McMill", tm$source_site), ]
  anza <- tm[grepl("Anza", tm$source_site), ]
  cat(sprintf("\n=== %s ===\n", model_key))
  for (t in names(TYPES)) {
    v <- x[pr$pair_type == t]
    cat(sprintf("%-22s n %3d  median %.3f  max %.3f  | Anza to HV at %5.1f%%\n",
                TYPES[t], length(v), median(v), max(v),
                100 * mean(v <= anza$offset)))
  }
  cat(sprintf("Anza to Hidden Valley %.3f; McMillan %.3f to %.3f\n",
              anza$offset, min(mcm$offset), max(mcm$offset)))
}


################### Figures ###################################################

### unconditioned first; the legend only on the right panel
save_fig(file.path(FIG_DIR, "quino_translocation_offset"), 17, 6.6, function() {
  par(mfrow = c(1, 2))
  draw_hist("unconditioned", tag = "d")
  draw_hist("conditioned",   tag = "e", show_legend = TRUE)
  par(mfrow = c(1, 1))
})

for (m in c("unconditioned", "conditioned")) summarise_model(m)

cat("\nWrote figures to", FIG_DIR, "\n")