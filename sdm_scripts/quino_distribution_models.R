### Author: Kentaro Matsunaga (kenmat@g.ucla.edu)
### Claude (Anthropic) was used to standardize and format this script.

### Random forest distribution models for Quino, and their projections.
###
###   - down-sampled random forest (Valavi et al. 2021), 1,000 trees, each
###     drawn on equal numbers of presences and background (see
###     quino_common.R)
###   - 3-fold spatial block cross-validation (flexsdm::part_sblock)
###   - the extent is the minimum convex polygon of the occurrences, buffered
###     by 50 km
###   - 3 predictor sets x {without, with} the host-plant layer x 3 ways of
###     handling sampling bias = 18 models
###   - each is fitted on the 1991-2020 normal and projected to five
###     scenarios: the 1901-1930 normal (a hindcast), 1991-2020, and SSP2-4.5,
###     SSP3-7.0, and SSP5-8.5 for 2071-2100, giving 90 predictions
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
### hostplant_distribution_models.R, matched to scenario. The host plants
### always use target-group background, whatever the bias handling here.
###
### Novelty is not computed here; quino_shape.R does that afterwards.
###
### Run this after hostplant_distribution_models.R.
###
### Shared settings and functions are in quino_common.R. Set QUINO_SDM to the
### folder holding it; it defaults to the current directory.

### resume = FALSE regenerates everything, which keeps models, predictions and
### summaries mutually consistent. Set TRUE only to resume an interrupted run.
resume <- FALSE
source(file.path(Sys.getenv("QUINO_SDM", "."), "quino_common.R"))

set.seed(20260913)

### ---------------------------------------------------------------------
### 1. Occurrences and study area
### ---------------------------------------------------------------------

message("Reading quino occurrences")
quino_pts <- read_occ_csv(occ_quino, land_mask)
quino_sa  <- study_area(quino_pts, buffer_m)
writeVector(quino_sa, file.path(dirs$studyarea, "quino_mcp50km.gpkg"), overwrite = TRUE)

### The presences the models actually see: one record per 300 m cell, as
### thin_to_cells() leaves them. Saved so the exact training points can be
### mapped or checked outside R.
thin_dir <- file.path(root, "occurrences", "thinned_shp")
dir.create(thin_dir, recursive = TRUE, showWarnings = FALSE)
writeVector(quino_pts, file.path(thin_dir, "quino_thinned.shp"), overwrite = TRUE)
message("thinned presences: ", nrow(quino_pts), " -> ", thin_dir)

### Fail early and clearly if stage 1 has not been run.
for (scn in scenarios) invisible(host_layer(scn))

### ---------------------------------------------------------------------
### 2. Backgrounds
### ---------------------------------------------------------------------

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

### ---------------------------------------------------------------------
### 3. Environmental filtering of the presences (occfilt arm)
### ---------------------------------------------------------------------

message("\nEnvironmental filtering of presences")
pc_layers <- build_pc_layers(build_stack("present")[[predictor_sets$reduced]], quino_sa)
writeRaster(pc_layers, file.path(dirs$studyarea, "quino_filter_pcs.tif"),
            overwrite = TRUE, gdal = gdal_opt)

filt <- filter_occurrences(quino_pts, pc_layers)
writeVector(filt$pts, file.path(dirs$studyarea, "quino_occ_occfilt.gpkg"),
            overwrite = TRUE)
write.csv(filt$prop, file.path(dirs$summary, "occfilt_selection.csv"), row.names = FALSE)

### What each arm actually trains on. occfilt reuses the random arm's
### background points so the only thing that changes is the presence set.
arm_presences  <- function(arm) if (arm == "occfilt") filt$pts else quino_pts
arm_background <- function(arm) if (arm == "kde") bg$kde else bg$random

### ---------------------------------------------------------------------
### 4. Runs: 3 predictor sets x {nohost, host} x 3 bias arms
### ---------------------------------------------------------------------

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
    ### SHAPE ignores categorical predictors, so reduced and reduced_lc share
    ### one novelty surface. quino_shape.R writes under this label.
    shape_label = paste(cont_set_label(r$set), r$host, r$bias, sep = "_"),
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

### ---------------------------------------------------------------------
### 5. Summaries
### ---------------------------------------------------------------------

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

message("\nDone. ", nrow(runs), " quino runs, ",
        nrow(runs) * length(scenarios), " predictions.")
message("Presences per arm: kde/random ", nrow(crds(quino_pts)),
        ", occfilt ", nrow(crds(filt$pts)))
message("Next: quino_shape.R")
