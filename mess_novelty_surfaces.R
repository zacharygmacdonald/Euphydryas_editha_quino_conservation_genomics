# Author: Kentaro Matsunaga (kenmat@g.ucla.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# mess_novelty_surfaces.R. Multivariate environmental similarity surfaces
# (MESS; Elith et al. 2010) for the Quino distribution models: for each
# continuous predictor set, host-plant treatment, bias treatment, and climate
# scenario, how far each cell of the study area lies from the training data,
# and which predictor is most dissimilar.
#
# Inputs:  $OUT_DIR/sdm/models/rf_<run>.rds (fitted models with their training
#            data, from species_distribution_models.R)
#          $OUT_DIR/sdm/hostplants/host_max_<scenario>.tif (combined host-plant
#            layer)
#          $OUT_DIR/sdm/studyarea/quino_mcp50km.gpkg (Quino study area)
#          the predictor rasters under $DATA_DIR/sdm/ (read through
#            sdm_common.R)
# Outputs: $OUT_DIR/sdm/novelty/mess_<continuous_set>_<host>_<bias>_<scenario>.tif
#            (layers mess and mod, the most dissimilar predictor)
#          $OUT_DIR/sdm/novelty/mess_variables.csv (predictor behind each mod
#            code)
#          $OUT_DIR/sdm/summary/mess_summary.csv (per-surface summaries)
# Usage:   Rscript mess_novelty_surfaces.R

### Runs after species_distribution_models.R. One surface is written per
### distinct continuous predictor set: MESS ignores landcover, so reduced and
### reduced_lc give the same answer and share one surface. The runs.csv table
### from species_distribution_models.R maps each run to its surface through
### the novelty_label column. With resume = TRUE, a surface already written is
### skipped only if it is newer than the model it came from, so refitted models
### are picked up.

resume <- TRUE
local({
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  d <- if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else getwd()
  source(file.path(d, "sdm_common.R"), local = globalenv())
})

### Aggregation factor for the MESS surfaces. At 1, MESS is computed at the
### predictor resolution; larger values average cells first.
mess_aggreg <- 1

### Which runs get a novelty surface:
###   "nohost" 2 continuous sets x 3 bias x nohost x 5 scn = 30
###   "host"   2 continuous sets x 3 bias x host   x 5 scn = 30
###   "full"   1 continuous set  x 3 bias x both   x 5 scn = 30
###   "all"    2 continuous sets x 3 bias x both   x 5 scn = 60
### The "host" surfaces include hostsuit, so they measure novelty in the same
### space the host models see.
novelty_subset <- "all"

quino_sa <- vect(file.path(dirs$studyarea, "quino_mcp50km.gpkg"))

### Work list

runs <- expand.grid(
  set  = names(predictor_sets),
  host = c("nohost", "host"),
  bias = bias_arms,
  stringsAsFactors = FALSE
)
runs$run <- paste(runs$set, runs$host, runs$bias, sep = "_")
runs$cont_set <- cont_set_label(runs$set)
runs$novelty_label <- paste(runs$cont_set, runs$host, runs$bias, sep = "_")

### One representative run per novelty_label. reduced and reduced_lc collapse
### to the same entry; the reduced fit is used because it carries no factor
### column.
work <- runs[!duplicated(runs$novelty_label), ]

work <- switch(novelty_subset,
  nohost = work[work$host == "nohost", ],
  host   = work[work$host == "host", ],
  full   = work[work$cont_set == "full", ],
  all    = work,
  stop("novelty_subset must be one of: nohost, host, full, all")
)

message(nrow(runs), " butterfly runs -> ",
        length(unique(runs$novelty_label)), " distinct novelty settings -> ",
        nrow(work), " kept by novelty_subset = '", novelty_subset, "'")
message(nrow(work) * length(scenarios), " MESS surfaces to compute\n")

### MESS (Elith et al. 2010, Methods Ecol. Evol.)
###
### For one predictor, the similarity of a cell to the training data is:
###
###   f = percentage of training values at or below the cell value
###   f = 0            ->  100 * (p - min) / (max - min)     negative, below the range
###   0 <  f <= 50     ->  2 * f
###   50 < f < 100     ->  2 * (100 - f)
###   f = 100          ->  100 * (max - p) / (max - min)     negative, above the range
###
### MESS is the minimum of those values across predictors, so it is set by the
### single most dissimilar predictor. 100 = the cell sits at the median of the
### training data for every predictor, 0 = it is at the edge of the range for at
### least one, and negative = outside the training range, with the value scaled
### by how far outside. MoD ("most dissimilar variable") records which predictor
### produced the minimum; its codes are written to mess_variables.csv.
###
### MESS is univariate: it asks whether each predictor is inside its own
### training range, so it does not flag a new combination of otherwise ordinary
### values.

mess_layer <- function(r, tv) {
  tv <- sort(tv[is.finite(tv)])
  n <- length(tv); mn <- tv[1]; mx <- tv[n]
  app(r, function(p) {
    f <- 100 * findInterval(p, tv) / n
    ifelse(f == 0,  100 * (p - mn) / (mx - mn),
    ifelse(f <= 50, 2 * f,
    ifelse(f < 100, 2 * (100 - f),
                    100 * (mx - p) / (mx - mn))))
  })
}

mess_one <- function(fitted, stack_scn, area, out_path, src_path = NULL) {
  up_to_date <- file.exists(out_path) &&
    (is.null(src_path) || file.mtime(out_path) > file.mtime(src_path))
  if (resume && up_to_date) {
    message("    skip (exists): ", basename(out_path))
    return(invisible(NULL))
  }
  t0 <- tic()

  cont <- setdiff(fitted$vars, fitted$factors)
  env  <- mask(crop(stack_scn[[cont]], area), area)
  if (mess_aggreg > 1) env <- aggregate(env, fact = mess_aggreg, fun = "mean", na.rm = TRUE)
  td <- as.data.frame(fitted$data)[, cont, drop = FALSE]

  sim <- rast(lapply(cont, function(v) mess_layer(env[[v]], td[[v]])))
  names(sim) <- cont
  out <- c(min(sim), which.min(sim))
  names(out) <- c("mess", "mod")

  writeRaster(out, out_path, overwrite = TRUE, gdal = gdal_opt)
  toc(t0, paste("MESS", basename(out_path)))
  invisible(out)
}

### MoD codes are layer positions, which differ between predictor sets, so the
### lookup is written out with the surfaces.
mess_vars <- list()

for (i in seq_len(nrow(work))) {
  w <- work[i, ]
  message("[", i, "/", nrow(work), "] ", w$novelty_label, "  (from fit: ", w$run, ")")

  fit_path <- file.path(dirs$models, paste0("rf_", w$run, ".rds"))
  if (!file.exists(fit_path)) {
    warning("missing fit object, skipping: ", fit_path); next
  }
  fitted <- readRDS(fit_path)

  ### MESS needs the training frame and the predictor list saved with the fit.
  if (is.null(fitted$data) || is.null(fitted$vars)) {
    warning("fit object has no $data/$vars, skipping: ", basename(fit_path))
    next
  }

  for (scn in scenarios) {
    hl <- if (w$host == "host") host_layer(scn) else NULL
    stack_scn <- build_stack(scn, hl)
    mess_one(fitted, stack_scn, quino_sa, src_path = fit_path,
             out_path = file.path(dirs$novelty,
                                  paste0("mess_", w$novelty_label, "_", scn, ".tif")))
  }
  cont <- setdiff(fitted$vars, fitted$factors)
  mess_vars[[w$novelty_label]] <- data.frame(novelty_label = w$novelty_label,
                                           mod_code = seq_along(cont),
                                           variable = cont)
}

if (length(mess_vars)) {
  write.csv(do.call(rbind, mess_vars),
            file.path(dirs$novelty, "mess_variables.csv"), row.names = FALSE)
}

### Summary

mess_files <- list.files(dirs$novelty, pattern = "^mess_.*\\.tif$", full.names = TRUE)
if (length(mess_files)) {
  mess_summary <- do.call(rbind, lapply(mess_files, function(f) {
    rr <- rast(f)[["mess"]]
    nm <- sub("^mess_", "", tools::file_path_sans_ext(basename(f)))
    parts <- strsplit(nm, "_")[[1]]
    data.frame(
      file        = basename(f),
      novelty_label = paste(parts[-length(parts)], collapse = "_"),
      scenario    = parts[length(parts)],
      mess_mean   = as.numeric(global(rr, "mean", na.rm = TRUE)[1, 1]),
      mess_median = as.numeric(global(rr, function(x, ...) median(x, na.rm = TRUE))[1, 1]),
      mess_p05    = as.numeric(global(rr, function(x, ...)
                      stats::quantile(x, 0.05, na.rm = TRUE))[1, 1]),
      mess_min    = as.numeric(global(rr, "min", na.rm = TRUE)[1, 1]),
      ### share of the study area outside the training range of at least one
      ### predictor, where the model has to extrapolate
      pct_novel   = 100 * as.numeric(global(rr < 0, "mean", na.rm = TRUE)[1, 1]))
  }))
  write.csv(mess_summary, file.path(dirs$summary, "mess_summary.csv"), row.names = FALSE)
  message("\n", nrow(mess_summary), " MESS surfaces summarized in ",
          file.path(dirs$summary, "mess_summary.csv"))
}
