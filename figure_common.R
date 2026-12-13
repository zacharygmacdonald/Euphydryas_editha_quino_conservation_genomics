# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# figure_common.R. Figure helpers shared by the figure scripts, kept in one
# place so that every figure is written the same way: save_fig writes a figure
# as a PDF and a JPEG, and nice_axis chooses axis ticks and limits.
#
# Inputs:  none
# Outputs: none of its own; save_fig writes to the path the calling script gives
# Usage:   source(file.path(REPO, "figure_common.R"))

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


### Ticks and limits for one axis. The limits are rounded outward to the
### nearest labeled values unless that extends the axis by more than `expand`
### of the data range at either end; then the limits follow the data and the
### ticks sit inside them.
nice_axis <- function(lim, n = 5, expand = 0.12) {
  lim <- range(lim, finite = TRUE); span <- diff(lim)
  tk <- pretty(lim, n = n); out <- range(tk)
  if (span > 0 && (lim[1] - out[1] > expand * span || out[2] - lim[2] > expand * span)) {
    tk <- tk[tk >= lim[1] & tk <= lim[2]]; out <- lim
  }
  list(ticks = tk, lim = out)
}
