# Author: Kentaro Matsunaga (kenmat@g.ucla.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# species_distribution_models.R. Fits random forest distribution models for the
# five larval host plants of Quino, combines them into one host-plant layer,
# and fits 18 Quino models with and without that layer, each projected to five
# climate scenarios.
#
# Inputs:  $DATA_DIR/sdm/predictors/otherPredictors.tif and landcover.tif (soil, terrain, and other static predictors)
#          $DATA_DIR/sdm/climateNA/climatena_rasters/normal/normal_1991-2020_filled.tif and
#            .../{ssp245,ssp370,ssp585}/<ssp>_2071-2100_filled.tif (ClimateNA present and future)
#          $DATA_DIR/sdm/climateNAlayers/ClimateNA/normal_1901-1930/normal_1901-1930_filled.tif (hindcast)
#          $DATA_DIR/sdm/occurrences/quino_occurrences_combined.csv (Quino records with lat and lon columns)
#          $DATA_DIR/sdm/occurrences/raw/<host plant>.csv (GBIF exports for the five host plants)
#          $DATA_DIR/sdm/tracheophyta_NA/tracheophyta_north_america.csv (GBIF vascular-plant export, target-group background)
# Outputs: $OUT_DIR/sdm/studyarea/, hostplants/, models/, predictions/, and summary/ (novelty/ is filled by mess_novelty_surfaces.R)
#          $OUT_DIR/sdm/predictions/<set>_<host>_<bias>_<scenario>.tif, e.g. full_host_random_present.tif
#          $OUT_DIR/sdm/occurrences/thinned_shp/quino_thinned.shp
# Usage:   Rscript species_distribution_models.R

### Every model is a down-sampled random forest (Valavi et al. 2021) with
### 3-fold spatial block cross-validation, fitted on the 1991-2020 climate
### normal and projected to five scenarios: the 1901-1930 normal (a
### hindcast), 1991-2020, and SSP2-4.5, SSP3-7.0, and SSP5-8.5 for 2071-2100.
###
### Sections, run in order:
###   1. Shared settings and functions, in sdm_common.R: file locations,
###      predictor sets, occurrence and background helpers, model fitting, and
###      projection.
###   2. Host plants: one model per host plant, and the combined host-plant
###      layer, the per-cell maximum of the five suitability surfaces.
###   3. Quino: 18 models and 90 projections, with and without the combined
###      host-plant layer from section 2.
###
### mess_novelty_surfaces.R computes the MESS novelty surfaces afterwards.

### 1. Shared settings and functions, in sdm_common.R

local({
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  d <- if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else getwd()
  source(file.path(d, "sdm_common.R"), local = globalenv())
})

### 2. Host plants
###
### Distribution models for the five larval host plants of Quino, and the
### combined host-plant layer that the Quino models use as a predictor.
###
###   Plantago erecta, Plantago patagonica, Collinsia concolor,
###   Cordylanthus rigidus, Sairocarpus coulterianus
###
### For each species:
###   - presences come from its GBIF export, thinned to one per 300-m cell
###   - its extent is the minimum convex polygon of its occurrences,
###     buffered by 50 km
###   - background is 10,000 target-group points drawn from Tracheophyta
###     records inside that extent, weighted by the number of target-group
###     records per cell
###   - predictors are soil (bd, cec, ocs), terrain (TRI, heat load), and
###     climate
###   - the model is a down-sampled random forest with 3-fold spatial block
###     cross-validation (section 1)
###   - it is fitted on the 1991-2020 normal and projected to all five
###     scenarios over its own extent joined with the Quino extent, so that
###     the combined layer has a value everywhere Quino is modeled
###
### The combined layer is the per-cell maximum of the five suitability
### surfaces, cropped to the Quino extent:
###   host_max_<scenario>.tif    the highest suitability
###   host_which_<scenario>.tif  which species gave it, coded 1 to 5 (see
###                              summary/host_species.csv)

### resume = FALSE regenerates every host-plant surface. With TRUE, surfaces
### that already exist are skipped, which suits only an interrupted run with
### unchanged settings.
resume <- FALSE

set.seed(20260919)

### 2.1 Quino study area (needed as a prediction floor for every species)

message("Reading Quino occurrences (for the study area only)")
quino_pts <- read_occ_csv(occ_quino, land_mask)
quino_sa  <- study_area(quino_pts, buffer_m)
writeVector(quino_sa, file.path(dirs$studyarea, "quino_mcp50km.gpkg"), overwrite = TRUE)

### 2.2 Target-group cell table (read once, cached)

message("\nBuilding target-group background pool")
tgb <- build_tgb_cells()

### 2.3 One model per host plant

host_fits <- list()
host_perf <- list()
host_folds <- list()
host_thr  <- list()
host_imp  <- list()
host_meta <- list()

for (i in seq_len(nrow(host_species))) {
  sp   <- host_species[i, ]
  slug <- sp$slug
  message("\n[host ", i, "/", nrow(host_species), "] ", sp$label)

  pts <- read_occ_gbif(file.path(raw_dir, sp$file), land_mask)
  sa  <- study_area(pts, buffer_m)
  writeVector(sa, file.path(dirs$studyarea, paste0(slug, "_mcp50km.gpkg")),
              overwrite = TRUE)
  writeVector(pts, file.path(dirs$studyarea, paste0(slug, "_occ.gpkg")),
              overwrite = TRUE)

  bg <- draw_tgb_background(tgb, sa, n_bg)
  writeVector(bg, file.path(dirs$studyarea, paste0(slug, "_bg_tgb.gpkg")),
              overwrite = TRUE)

  pa  <- pa_table(pts, bg)
  fit <- fit_one(pa, build_stack("present"), host_vars, slug, slug)
  save_fit(fit, slug)
  host_fits[[slug]] <- fit

  p <- fit$performance
  p$run <- slug; p$species <- sp$label; p$background <- "tgb"
  host_perf[[slug]]  <- p
  host_folds[[slug]] <- fit$performance_folds
  host_thr[[slug]]   <- fit$thresholds
  host_imp[[slug]]   <- fit$importance

  host_meta[[slug]] <- data.frame(
    code = sp$code, slug = slug, species = sp$label,
    n_presence   = sum(fit$data$pr_ab == 1),
    n_background = sum(fit$data$pr_ab == 0),
    block_size   = fit$block$cell_size[1]
  )

  ### Predict over its own study area unioned with the Quino study area, so the
  ### per-cell maximum later has a value for every Quino cell even where the
  ### species' own MCP does not reach.
  area <- aggregate(rbind(sa, quino_sa))
  for (scn in scenarios) {
    project_one(fit, build_stack(scn), area,
                file.path(dirs$hostplants, paste0(slug, "_", scn, ".tif")))
  }
}

### 2.4 Combined host-plant layer: per-cell maximum across the five

message("\nCombining host-plant surfaces")

for (scn in scenarios) {
  out_max   <- host_path(scn)
  out_which <- file.path(dirs$hostplants, paste0("host_which_", scn, ".tif"))
  if (resume && file.exists(out_max) && file.exists(out_which)) {
    message("  skip (exists): ", basename(out_max))
    next
  }
  t0 <- tic()

  ### All five cropped and masked to the Quino study area puts them on one
  ### identical grid, which is what makes a per-cell comparison valid.
  s <- rast(lapply(host_species$slug, function(sl) {
    r <- rast(file.path(dirs$hostplants, paste0(sl, "_", scn, ".tif")))
    mask(crop(r, quino_sa), quino_sa)
  }))
  names(s) <- host_species$slug

  ### Per-cell argmax: which.lyr(x == max(x)) returns the first layer equal
  ### to the maximum, so ties go to the first layer in host_species order.
  hmax   <- max(s, na.rm = TRUE)
  hwhich <- which.lyr(s == hmax)
  hwhich <- mask(hwhich, hmax)          ### keep the two footprints identical

  names(hmax)   <- "hostsuit"
  names(hwhich) <- "host_species_code"

  writeRaster(hmax,   out_max,   overwrite = TRUE, gdal = gdal_opt)
  writeRaster(hwhich, out_which, overwrite = TRUE, gdal = gdal_opt)
  toc(t0, paste("combine", scn))
}

### 2.5 Summaries

write.csv(do.call(rbind, host_meta),
          file.path(dirs$summary, "host_species.csv"), row.names = FALSE)
write.csv(do.call(rbind, host_perf),
          file.path(dirs$summary, "host_performance.csv"), row.names = FALSE)
write.csv(do.call(rbind, host_folds),
          file.path(dirs$summary, "host_performance_folds.csv"), row.names = FALSE)
write.csv(do.call(rbind, host_thr),
          file.path(dirs$summary, "host_thresholds.csv"), row.names = FALSE)
write.csv(do.call(rbind, host_imp),
          file.path(dirs$summary, "host_importance.csv"), row.names = FALSE)

### Share of the Quino study area where each species gives the maximum, per
### scenario, which shows whether one species dominates the combined layer.
share <- do.call(rbind, lapply(scenarios, function(scn) {
  w <- rast(file.path(dirs$hostplants, paste0("host_which_", scn, ".tif")))
  f <- freq(w)
  f$scenario <- scn
  f$species <- host_species$label[match(f$value, host_species$code)]
  f$pct <- round(100 * f$count / sum(f$count), 2)
  f[, c("scenario", "value", "species", "count", "pct")]
}))
write.csv(share, file.path(dirs$summary, "host_which_share.csv"), row.names = FALSE)

message("\nDone. 5 host-plant models, ", 5 * length(scenarios), " species projections, ",
        length(scenarios), " combined layers.")
message("Next: Quino models")
print(share)

### 3. Quino
###
### Random forest distribution models for Quino, and their projections.
###
###   - down-sampled random forest, 1,000 trees, each drawn on equal numbers
###     of presences and background (section 1)
###   - 3-fold spatial block cross-validation (flexsdm::part_sblock)
###   - the extent is the minimum convex polygon of the occurrences, buffered
###     by 50 km
###   - 3 predictor sets x {without, with} the host-plant layer x 3 ways of
###     handling sampling bias = 18 models
###   - each is fitted on the 1991-2020 normal and projected to the five
###     scenarios, giving 90 predictions
###
### The three ways of handling sampling bias:
###   kde      all presences, with background drawn in proportion to a kernel
###            density estimate of survey effort, floored so that no cell is
###            unreachable
###   random   all presences, with uniform random background (no correction)
###   occfilt  presences thinned by environmental filtering, with the same
###            random background as the random models
###
### Environmental filtering follows Velazco et al. (2021): occurrences are
### filtered with occfilt_env across a range of bin counts on the first three
### principal components, and occfilt_select picks the bin count that best
### trades records kept against spatial autocorrelation. It corrects the
### presences rather than the background, which is why it is paired with the
### uncorrected background.
###
### The models with host plants use the combined host-plant layer from
### section 2, matched to scenario. The host plants always use target-group
### background, whatever the bias handling here.

### resume = FALSE regenerates everything, which keeps models, predictions, and
### summaries mutually consistent. Set TRUE only to resume an interrupted run.
resume <- FALSE

set.seed(20260913)

### 3.1 Occurrences and study area

message("Reading Quino occurrences")
quino_pts <- read_occ_csv(occ_quino, land_mask)
quino_sa  <- study_area(quino_pts, buffer_m)
writeVector(quino_sa, file.path(dirs$studyarea, "quino_mcp50km.gpkg"), overwrite = TRUE)

### The presences the models see: one record per 300 m cell, as
### thin_to_cells() leaves them. Saved so the exact training points can be
### mapped or checked outside R.
thin_dir <- file.path(res_dir, "occurrences", "thinned_shp")
dir.create(thin_dir, recursive = TRUE, showWarnings = FALSE)
writeVector(quino_pts, file.path(thin_dir, "quino_thinned.shp"), overwrite = TRUE)
message("thinned presences: ", nrow(quino_pts), " -> ", thin_dir)

### Stop early if the combined host-plant layers are missing.
for (scn in scenarios) invisible(host_layer(scn))

### 3.2 Backgrounds

message("\nBuilding bias surface and background points")
quino_bias <- kde_surface(quino_pts, quino_sa)
writeRaster(quino_bias, file.path(dirs$studyarea, "quino_bias_kde.tif"),
            overwrite = TRUE, gdal = gdal_opt)

bg <- list(
  kde    = draw_background(quino_sa, n_bg, "kde", quino_bias),
  random = draw_background(quino_sa, n_bg, "random")
)
for (b in names(bg)) {
  writeVector(bg[[b]], file.path(dirs$studyarea, paste0("quino_bg_", b, ".gpkg")),
              overwrite = TRUE)
}

### 3.3 Environmental filtering of the presences (occfilt arm)

message("\nEnvironmental filtering of presences")
pc_layers <- build_pc_layers(build_stack("present")[[predictor_sets$reduced]], quino_sa)
writeRaster(pc_layers, file.path(dirs$studyarea, "quino_filter_pcs.tif"),
            overwrite = TRUE, gdal = gdal_opt)

filt <- filter_occurrences(quino_pts, pc_layers)
writeVector(filt$pts, file.path(dirs$studyarea, "quino_occ_occfilt.gpkg"),
            overwrite = TRUE)
write.csv(filt$prop, file.path(dirs$summary, "occfilt_selection.csv"), row.names = FALSE)

### What each arm trains on. occfilt reuses the random arm's
### background points so the only thing that changes is the presence set.
arm_presences  <- function(arm) if (arm == "occfilt") filt$pts else quino_pts
arm_background <- function(arm) if (arm == "kde") bg$kde else bg$random

### 3.4 Runs: 3 predictor sets x {nohost, host} x 3 bias arms

runs <- expand.grid(
  set  = names(predictor_sets),
  host = c("nohost", "host"),
  bias = bias_arms,
  stringsAsFactors = FALSE
)
runs$run <- paste(runs$set, runs$host, runs$bias, sep = "_")

perf_all <- list()
folds_all <- list()
thr_all   <- list()
imp_all  <- list()
run_meta <- list()
### Spatial blocks are cached per bias arm, so the fold assignment is identical
### for every run in an arm and only needs saving once.
fold_saved <- character(0)
block_info <- list()

for (i in seq_len(nrow(runs))) {
  r <- runs[i, ]
  label <- r$run
  message("\n[", i, "/", nrow(runs), "] ", label)

  vars <- predictor_sets[[r$set]]
  if (r$host == "host") vars <- c(vars, "hostsuit")

  hl  <- if (r$host == "host") host_layer("present") else NULL
  pa  <- pa_table(arm_presences(r$bias), arm_background(r$bias))
  ### Partition cache is keyed by arm, because the point set differs per arm.
  fit <- fit_one(pa, build_stack("present", hl), vars, label, r$bias)
  save_fit(fit, label)

  ### Save the CV fold assignment the first time each arm is fitted: every
  ### training point (presences and background) with the block it fell in, plus
  ### part_sblock's chosen block geometry. Lets the folds be mapped later
  ### without opening a model object.
  if (!r$bias %in% fold_saved) {
    fd <- as.data.frame(fit$data)[, c("x", "y", "pr_ab", ".part")]
    names(fd)[names(fd) == ".part"] <- "fold"
    writeVector(vect(fd, geom = c("x", "y"), crs = crs_use, keepgeom = TRUE),
                file.path(dirs$studyarea, paste0("quino_folds_", r$bias, ".gpkg")),
                overwrite = TRUE)
    block_info[[r$bias]] <- data.frame(bias = r$bias, from_run = label,
                                       n_folds = length(unique(fd$fold)),
                                       n_points = nrow(fd),
                                       as.data.frame(fit$block))
    fold_saved <- c(fold_saved, r$bias)
    message("    folds saved: quino_folds_", r$bias, ".gpkg  (",
            paste(table(fd$fold), collapse = "/"), " points per fold)")
  }

  p <- fit$performance
  p$run <- label; p$set <- r$set; p$host <- r$host; p$bias <- r$bias
  perf_all[[label]]  <- p
  folds_all[[label]] <- fit$performance_folds
  thr_all[[label]]   <- fit$thresholds
  imp_all[[label]]   <- fit$importance

  run_meta[[label]] <- data.frame(
    run = label, set = r$set, host = r$host, bias = r$bias,
    n_predictors = length(vars),
    predictors = paste(vars, collapse = ";"),
    ### MESS uses the continuous predictors only, so reduced and reduced_lc
    ### share one novelty surface. mess_novelty_surfaces.R writes under this
    ### label.
    novelty_label = paste(cont_set_label(r$set), r$host, r$bias, sep = "_"),
    block_size = fit$block$cell_size[1],
    n_presence = sum(fit$data$pr_ab == 1),
    n_background = sum(fit$data$pr_ab == 0)
  )

  for (scn in scenarios) {
    hl_scn <- if (r$host == "host") host_layer(scn) else NULL
    project_one(fit, build_stack(scn, hl_scn), quino_sa,
                file.path(dirs$predictions, paste0(label, "_", scn, ".tif")))
  }
}

### 3.5 Summaries

write.csv(do.call(rbind, perf_all),
          file.path(dirs$summary, "performance.csv"), row.names = FALSE)
write.csv(do.call(rbind, folds_all),
          file.path(dirs$summary, "performance_folds.csv"), row.names = FALSE)
write.csv(do.call(rbind, thr_all),
          file.path(dirs$summary, "thresholds.csv"), row.names = FALSE)
write.csv(do.call(rbind, imp_all),
          file.path(dirs$summary, "importance.csv"), row.names = FALSE)
write.csv(do.call(rbind, run_meta),
          file.path(dirs$summary, "runs.csv"), row.names = FALSE)
write.csv(do.call(rbind, block_info),
          file.path(dirs$summary, "spatial_blocks.csv"), row.names = FALSE)

message("\nDone. ", nrow(runs), " Quino runs, ",
        nrow(runs) * length(scenarios), " predictions.")
message("Presences per arm: kde/random ", nrow(crds(quino_pts)),
        ", occfilt ", nrow(crds(filt$pts)))
message("Next: mess_novelty_surfaces.R")
