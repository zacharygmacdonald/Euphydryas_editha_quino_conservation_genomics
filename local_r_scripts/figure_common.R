###  figure_common.R. Figure helpers shared by the scripts in this folder, kept
### in one place so that every figure is written the same way.
###
### Author: Zachary G. MacDonald (zmacdona@ucr.edu)
### Claude (Anthropic) was used to standardize and format this script.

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


### A tick axis that does not crowd its labels.
nice_axis <- function(lim, n = 5, expand = 0.12) {
  lim <- range(lim, finite = TRUE); span <- diff(lim)
  tk <- pretty(lim, n = n); out <- range(tk)
  if (span > 0 && (lim[1] - out[1] > expand * span || out[2] - lim[2] > expand * span)) {
    tk <- tk[tk >= lim[1] & tk <= lim[2]]; out <- lim
  }
  list(ticks = tk, lim = out)
}
