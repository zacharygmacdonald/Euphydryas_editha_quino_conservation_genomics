### Author: Kentaro Matsunaga (kenmat@g.ucla.edu)
### Claude (Anthropic) was used to standardize and format this script.

### Distribution models for the five larval host plants of Quino, and the
### combined host-plant layer that the butterfly models use as a predictor.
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
###   - the model is a down-sampled random forest (Valavi et al. 2021) with
###     3-fold spatial block cross-validation (see quino_common.R)
###   - it is fitted on the 1991-2020 normal and projected to all five
###     scenarios (the 1901-1930 hindcast, 1991-2020, and the three SSPs)
###     over its own extent joined with the Quino extent, so that the
###     combined layer has a value everywhere Quino is modelled
###
### The combined layer is the per-cell maximum of the five suitability
### surfaces, cropped to the Quino extent:
###   host_max_<scenario>.tif    the highest suitability
###   host_which_<scenario>.tif  which species gave it, coded 1 to 5 (see
###                              summary/host_species.csv)
###
### Run this before quino_distribution_models.R.
###
### Shared settings and functions are in quino_common.R. Set QUINO_SDM to the
### folder holding it; it defaults to the current directory.

### resume = FALSE regenerates every hostplant surface, which is what a change
### to host_vars (e.g. dropping TD) requires: the saved rasters came from the
### old predictor set and would otherwise be skipped. Set TRUE only to resume
### an interrupted run.
resume <- FALSE
source(file.path(Sys.getenv("QUINO_SDM", "."), "quino_common.R"))

set.seed(20260919)

### ---------------------------------------------------------------------
### 1. Quino study area (needed as a prediction floor for every species)
### ---------------------------------------------------------------------

message("Reading quino occurrences (for the study area only)")
quino_pts <- read_occ_csv(occ_quino, land_mask)
quino_sa  <- study_area(quino_pts, buffer_m)
writeVector(quino_sa, file.path(dirs$studyarea, "quino_mcp50km.gpkg"), overwrite = TRUE)

### ---------------------------------------------------------------------
### 2. Target-group cell table (read once, cached)
### ---------------------------------------------------------------------

message("\nBuilding target-group background pool")
tgb <- build_tgb_cells()

### ---------------------------------------------------------------------
### 3. One model per hostplant
### ---------------------------------------------------------------------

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

  ### Predict over its own study area unioned with the quino study area, so the
  ### per-pixel maximum later has a value for every quino cell even where the
  ### species' own MCP does not reach.
  area <- aggregate(rbind(sa, quino_sa))
  for (scn in scenarios) {
    project_one(fit, build_stack(scn), area,
                file.path(dirs$hostplants, paste0(slug, "_", scn, ".tif")))
  }
}

### ---------------------------------------------------------------------
### 4. Combined hostplant layer: per-pixel maximum across the five
### ---------------------------------------------------------------------

message("\nCombining hostplant surfaces")

for (scn in scenarios) {
  out_max   <- host_path(scn)
  out_which <- file.path(dirs$hostplants, paste0("host_which_", scn, ".tif"))
  if (resume && file.exists(out_max) && file.exists(out_which)) {
    message("  skip (exists): ", basename(out_max))
    next
  }
  t0 <- tic()

  ### All five cropped and masked to the quino study area puts them on one
  ### identical grid, which is what makes a per-pixel comparison valid.
  s <- rast(lapply(host_species$slug, function(sl) {
    r <- rast(file.path(dirs$hostplants, paste0(sl, "_", scn, ".tif")))
    mask(crop(r, quino_sa), quino_sa)
  }))
  names(s) <- host_species$slug

  ### terra's documented argmax idiom. which.max() exists as a SpatRaster
  ### generic but its multi-layer behaviour is not pinned down in the docs,
  ### whereas which.lyr(x == max(x)) is unambiguous. Ties go to the first
  ### layer, i.e. the order in host_species.
  hmax   <- max(s, na.rm = TRUE)
  hwhich <- which.lyr(s == hmax)
  hwhich <- mask(hwhich, hmax)          # keep the two footprints identical

  names(hmax)   <- "hostsuit"
  names(hwhich) <- "host_species_code"

  writeRaster(hmax,   out_max,   overwrite = TRUE, gdal = gdal_opt)
  writeRaster(hwhich, out_which, overwrite = TRUE, gdal = gdal_opt)
  toc(t0, paste("combine", scn))
}

### ---------------------------------------------------------------------
### 5. Summaries
### ---------------------------------------------------------------------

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

### How much of the quino study area each species wins, per scenario. This is the
### quickest way to see whether one species is dominating the maximum.
share <- do.call(rbind, lapply(scenarios, function(scn) {
  w <- rast(file.path(dirs$hostplants, paste0("host_which_", scn, ".tif")))
  f <- freq(w)
  f$scenario <- scn
  f$species <- host_species$label[match(f$value, host_species$code)]
  f$pct <- round(100 * f$count / sum(f$count), 2)
  f[, c("scenario", "value", "species", "count", "pct")]
}))
write.csv(share, file.path(dirs$summary, "host_which_share.csv"), row.names = FALSE)

message("\nDone. 5 hostplant models, ", 5 * length(scenarios), " species projections, ",
        length(scenarios), " combined layers.")
message("Next: quino_distribution_models.R")
print(share)
