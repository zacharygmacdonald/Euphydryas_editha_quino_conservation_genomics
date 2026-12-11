###  structure_figure.R. Ancestry proportions from ADMIXTURE and fastSTRUCTURE,
### as stacked bars at each K, with the model selection criteria beside them.
###
### Author: Zachary G. MacDonald (zmacdona@ucr.edu)
### Claude (Anthropic) was used to standardize and format this script.
###
### WHY BOTH PROGRAMS. ADMIXTURE and fastSTRUCTURE fit the same model by
### different means and disagree about how many clusters the data support, so
### showing one alone would present a choice as a finding. They are drawn on
### one figure, at the same K values and in the same sample order, so the
### comparison is the figure rather than a claim made about it.
###
### WHY THE SELECTION CRITERIA ARE ON THE FIGURE. ADMIXTURE's cross-validation
### error and fastSTRUCTURE's chooseK are what justify reading any particular
### K, and a bar panel on its own invites reading the K the eye prefers.
###
### CLUSTER NUMBERING IS ARBITRARY. Neither program labels clusters
### consistently across K or across replicates, so the colours are aligned
### here by the group each cluster is most common in, and that alignment is
### cosmetic. Nothing below infers anything from a cluster's number.
###
### SAMPLE ORDER IS THE GROUPING, NOT THE RESULT. Individuals are ordered by
### region and then by locality, both read from the metadata, so that a block
### of shared ancestry can be read against geography. Sorting on ancestry
### proportion instead would manufacture the blocks the figure is meant to
### show.
###
### Usage: Rscript structure_figure.R

DATA <- Sys.getenv("QUINO_DATA", ".")
setwd(DATA)

### figure_common.R holds save_fig, which writes every figure as a PDF and a
### JPEG, and sits beside this script.
SCRIPT_DIR <- local({
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(sub("^--file=", "", a[1])) else "local_r_scripts"
})
source(file.path(Sys.getenv("SCRIPT_DIR", SCRIPT_DIR), "figure_common.R"))

################### Settings ###################################################

PAPER     <- "Euphydryas/quino/data/paper_data"
IND_CSV   <- file.path(PAPER, "metadata_individuals.csv")
CV_CSV    <- file.path(PAPER, "admixture_cv_error.csv")
CHOOSEK   <- file.path(PAPER, "faststructure_chooseK.csv")
FIG_DIR   <- "Euphydryas/quino/figures/structure"
PANEL_DIR <- file.path(FIG_DIR, "panels")

### The K values drawn as bars. K = 1 carries no structure to show, so it is
### read for the selection panels but not plotted.
K_SHOWN <- 2:4

### Which region each individual belongs to, and the order the regions appear
### in. These are the two groups the paper compares.
REGION_COL   <- "county"
REGION_ORDER <- c("Riverside", "SanDiego")
REGION_LAB   <- c(Riverside = "Riverside Co.", SanDiego = "San Diego Co.")

CLUSTER_COLS <- c("#2C6FA8", "#C8762B", "#5E9B52", "#8C3B1E", "#7A6FA8", "#B8A33A")
CEX_LAB <- 0.8
CEX_AX  <- 0.7

dir.create(PANEL_DIR, showWarnings = FALSE, recursive = TRUE)

for (f in c(IND_CSV, CV_CSV, CHOOSEK))
  if (!file.exists(f)) stop("missing input: ", f)

################### Sample order ###############################################

ind <- read.csv(IND_CSV, stringsAsFactors = FALSE)
if (!REGION_COL %in% names(ind))
  stop("metadata_individuals.csv has no ", REGION_COL, " column")
if (!"location_ID" %in% names(ind))
  stop("metadata_individuals.csv has no location_ID column")

reg <- gsub(" ", "", ind[[REGION_COL]])
if (!all(reg %in% REGION_ORDER))
  stop("an individual is in neither of the two regions: ",
       paste(setdiff(unique(reg), REGION_ORDER), collapse = ", "))
ind$region <- factor(reg, levels = REGION_ORDER)

ORD <- order(ind$region, ind$location_ID, ind$sample)
ind <- ind[ORD, ]
N   <- nrow(ind)

### Where each region and each locality starts, for the dividers and labels.
reg_runs <- rle(as.character(ind$region))
loc_runs <- rle(ind$location_ID)

################### Reading a Q matrix in the figure's order ###################

### Each Q file is a bare matrix whose row order is the sample order file that
### sits beside it, so the names are attached here before reordering. A file
### whose row count does not match that list is a mismatch rather than
### something to plot, so it stops the script.
read_Q <- function(path, K) {
  f <- file.path(PAPER, sprintf(path, K))
  if (!file.exists(f)) return(NULL)
  Q <- read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
  if (!"sample" %in% names(Q)) stop("no sample column in ", f)
  if (nrow(Q) != N) stop(f, " holds ", nrow(Q), " rows against ", N, " individuals")
  if (!setequal(Q$sample, ind$sample)) stop(f, " covers different individuals")
  M <- as.matrix(Q[match(ind$sample, Q$sample), setdiff(names(Q), "sample")])
  if (ncol(M) != K) stop(f, " holds ", ncol(M), " clusters at K = ", K)
  rs <- rowSums(M)
  if (max(abs(rs - 1)) > 1e-3) stop("rows of ", f, " do not sum to 1")
  M
}

### Cluster numbering is arbitrary, so clusters are ordered by the mean
### proportion they reach in the first region. This only chooses which colour
### each column is drawn in.
align <- function(M) {
  first <- ind$region == REGION_ORDER[1]
  M[, order(-colMeans(M[first, , drop = FALSE])), drop = FALSE]
}

################### Panels #####################################################

bar_panel <- function(M, label, bottom) {
  par(mar = c(if (bottom) 4.2 else 0.4, 3.4, 1.0, 0.6), cex = 1)
  ### names.arg is set empty because barplot otherwise labels every bar with
  ### the matrix row name, which is a row number and would overprint the panel.
  barplot(t(M), col = CLUSTER_COLS[seq_len(ncol(M))], border = NA, space = 0,
          axes = FALSE, xaxs = "i", yaxs = "i", ylim = c(0, 1),
          names.arg = rep("", nrow(M)))
  axis(2, at = c(0, 0.5, 1), las = 1, cex.axis = CEX_AX, tcl = -0.25, mgp = c(2, 0.5, 0))
  mtext("ancestry", side = 2, line = 2.2, cex = CEX_LAB)
  mtext(label, side = 3, line = 0.1, adj = 0, cex = CEX_LAB)

  ### Thin dividers between localities, heavier ones between regions, so the
  ### blocks can be read without a label on every bar.
  at_loc <- cumsum(loc_runs$lengths)
  segments(head(at_loc, -1), 0, head(at_loc, -1), 1, col = "white", lwd = 0.5)
  at_reg <- cumsum(reg_runs$lengths)
  segments(head(at_reg, -1), 0, head(at_reg, -1), 1, col = "grey10", lwd = 1.4)

  if (bottom) {
    mid <- cumsum(loc_runs$lengths) - loc_runs$lengths / 2
    axis(1, at = mid, labels = loc_runs$values, las = 2, tick = FALSE,
         cex.axis = 0.5, mgp = c(2, 0.2, 0))
    midr <- cumsum(reg_runs$lengths) - reg_runs$lengths / 2
    mtext(REGION_LAB[reg_runs$values], side = 1, line = 2.9, at = midr, cex = CEX_LAB)
  }
}

cv_panel <- function() {
  cv <- read.csv(CV_CSV, stringsAsFactors = FALSE)
  if (!all(c("K", "cv_error") %in% names(cv)))
    stop("admixture_cv_error.csv needs K and cv_error columns")
  par(mar = c(3.4, 3.6, 1.0, 0.6), cex = 1)
  ### Several seeds per K, so the spread is drawn rather than a single line.
  m <- tapply(cv$cv_error, cv$K, mean)
  Ks <- as.numeric(names(m))
  plot(cv$K, cv$cv_error, pch = 16, col = "grey65", cex = 0.5,
       xlab = "", ylab = "", axes = FALSE, xlim = range(Ks) + c(-0.3, 0.3))
  lines(Ks, m, col = CLUSTER_COLS[1], lwd = 1.6)
  points(Ks, m, pch = 16, col = CLUSTER_COLS[1], cex = 0.8)
  axis(1, at = Ks, cex.axis = CEX_AX, tcl = -0.25, mgp = c(2, 0.4, 0))
  axis(2, las = 1, cex.axis = CEX_AX, tcl = -0.25, mgp = c(2, 0.5, 0))
  mtext("K", side = 1, line = 1.9, cex = CEX_LAB)
  mtext("cross-validation error", side = 2, line = 2.6, cex = CEX_LAB)
  mtext("ADMIXTURE model selection", side = 3, line = 0.1, adj = 0, cex = CEX_LAB)
  best <- Ks[which.min(m)]
  cat(sprintf("ADMIXTURE: lowest mean cross-validation error at K = %d (%.5f)\n",
              best, min(m)))
}

choosek_panel <- function() {
  ck <- read.csv(CHOOSEK, stringsAsFactors = FALSE)
  if (!all(c("criterion", "K") %in% names(ck)))
    stop("faststructure_chooseK.csv needs criterion and K columns")
  tb <- table(ck$criterion, ck$K)
  par(mar = c(3.4, 3.6, 1.0, 0.6), cex = 1)
  barplot(tb, beside = TRUE, col = CLUSTER_COLS[seq_len(nrow(tb))], border = NA,
          axes = FALSE, xlab = "", ylab = "", space = c(0, 1.2),
          width = 0.35, xlim = c(0, max(3, ncol(tb) * 1.6)))
  axis(2, las = 1, cex.axis = CEX_AX, tcl = -0.25, mgp = c(2, 0.5, 0))
  mtext("K chosen", side = 1, line = 1.9, cex = CEX_LAB)
  mtext("replicates", side = 2, line = 2.6, cex = CEX_LAB)
  mtext("fastSTRUCTURE model selection", side = 3, line = 0.1, adj = 0, cex = CEX_LAB)
  legend("topright", bty = "n", cex = 0.6, fill = CLUSTER_COLS[seq_len(nrow(tb))],
         border = NA, legend = rownames(tb))
  for (cr in rownames(tb))
    cat(sprintf("fastSTRUCTURE, %s: K = %s\n", cr,
                paste(colnames(tb)[tb[cr, ] > 0], collapse = ", ")))
}

################### The figure #################################################

QA <- lapply(K_SHOWN, function(K) read_Q("admixture_Q_K%d.csv", K))
QF <- lapply(K_SHOWN, function(K) read_Q("faststructure_Q_K%d.csv", K))
names(QA) <- names(QF) <- K_SHOWN
if (all(vapply(QA, is.null, logical(1))) && all(vapply(QF, is.null, logical(1))))
  stop("no Q matrices found in ", PAPER)

cat("individuals:", N, "| localities:", length(loc_runs$values),
    "| K drawn:", paste(K_SHOWN, collapse = ", "), "\n")

draw <- function() {
  ### The last bar row carries the locality and region labels, so it needs the
  ### height its bottom margin takes up; otherwise its bars are squeezed flat.
  rows <- length(K_SHOWN) * 2
  layout(matrix(c(seq_len(rows), rows + 1, rows + 2), ncol = 1),
         heights = c(rep(1, rows - 1), 2.1, 1.6, 1.4))
  for (prog in c("ADMIXTURE", "fastSTRUCTURE")) {
    QQ <- if (prog == "ADMIXTURE") QA else QF
    for (K in K_SHOWN) {
      M <- QQ[[as.character(K)]]
      last <- prog == "fastSTRUCTURE" && K == max(K_SHOWN)
      if (is.null(M)) { plot.new(); mtext(sprintf("%s, K = %d: not available", prog, K),
                                          side = 3, line = 0.1, adj = 0, cex = CEX_LAB); next }
      bar_panel(align(M), sprintf("%s, K = %d", prog, K), bottom = last)
    }
  }
  cv_panel()
  choosek_panel()
}

save_fig(file.path(FIG_DIR, "quino_structure"), width = 7.2, height = 10.5, draw)
cat("\nWrote", file.path(FIG_DIR, "quino_structure"), "as a PDF and a JPEG\n")
