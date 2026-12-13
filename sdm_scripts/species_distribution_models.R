### Author: Kentaro Matsunaga (kenmat@g.ucla.edu)
### Claude (Anthropic) was used to standardize formatting and annotation across all scripts.

### Species distribution models for Quino and its five larval host plants.
### Every model is a down-sampled random forest (Valavi et al. 2021) with
### 3-fold spatial block cross-validation, fitted on the 1991-2020 climate
### normal and projected to five scenarios: the 1901-1930 normal (a
### hindcast), 1991-2020, and SSP2-4.5, SSP3-7.0, and SSP5-8.5 for 2071-2100.
###
### Sections, run in order:
###   1. Shared settings and functions: file locations, predictor sets,
###      occurrence and background helpers, model fitting, and projection.
###   2. Host plants: one model per host plant, and the combined host-plant
###      layer, the per-cell maximum of the five suitability surfaces.
###   3. Quino: 18 models and 90 projections, with and without the combined
###      host-plant layer from section 2.
###
### Usage:
###   Rscript species_distribution_models.R
### Set root, tgb_file, and root_past below to the folders holding the
### predictors, occurrences, and climate layers. Outputs go under
### <root>/results/. quino_shape.R computes the novelty surfaces afterwards.

### =====================================================================
### 1. Shared settings and functions
### =====================================================================

library(terra)
library(flexsdm)
library(randomForest)
library(MASS)
library(data.table)

terraOptions(progress = 0)

### Default for an interactive session. Each section below sets its own
### resume before it runs.
if (!exists("resume")) resume <- TRUE

### Paths

### Every data location is relative to QUINO_SDM (default: the current
### directory), which holds the project folders: predictors/, climateNA/,
### results/, the vascular-plant occurrence table under tracheophyta_NA/, and
### the 1901-1930 ClimateNA normal under climateNAlayers/ClimateNA/.
root     <- Sys.getenv("QUINO_SDM", ".")
tgb_file <- file.path(root, "tracheophyta_NA", "tracheophyta_north_america.csv")

path_other     <- file.path(root, "predictors", "otherPredictors.tif")
path_landcover <- file.path(root, "predictors", "landcover.tif")
root_past <- file.path(root, "climateNAlayers", "ClimateNA")

### Scenarios. Models are always fitted on "present"; every other entry is a
### projection target, backward or forward. The 1901-1930 normal lives in a
### separate folder but is the same grid, same band names, and same footprint.
path_clim <- c(
  past    = file.path(root_past, "normal_1901-1930/normal_1901-1930_filled.tif"),
  present = file.path(root, "climateNA/climatena_rasters/normal/normal_1991-2020_filled.tif"),
  ssp245  = file.path(root, "climateNA/climatena_rasters/ssp245/ssp245_2071-2100_filled.tif"),
  ssp370  = file.path(root, "climateNA/climatena_rasters/ssp370/ssp370_2071-2100_filled.tif"),
  ssp585  = file.path(root, "climateNA/climatena_rasters/ssp585/ssp585_2071-2100_filled.tif")
)

occ_quino <- file.path(root, "occurrences", "quino_occurrences_combined.csv")
raw_dir   <- file.path(root, "occurrences", "raw")

res_dir <- file.path(root, "results")
dirs <- list(
  studyarea   = file.path(res_dir, "studyarea"),
  hostplants  = file.path(res_dir, "hostplants"),
  models      = file.path(res_dir, "models"),
  predictions = file.path(res_dir, "predictions"),
  novelty     = file.path(res_dir, "novelty"),
  summary     = file.path(res_dir, "summary")
)
invisible(lapply(dirs, dir.create, recursive = TRUE, showWarnings = FALSE))

### Settings

crs_use   <- "EPSG:3310"
buffer_m  <- 50000     # MCP buffer for every study area
n_bg      <- 10000     # background points per model
n_folds   <- 3         # spatial block CV folds
gdal_opt  <- c("COMPRESS=DEFLATE", "PREDICTOR=2", "TILED=YES")
scenarios <- c("past", "present", "ssp245", "ssp370", "ssp585")

### Three ways of dealing with sampling bias in the butterfly models. The
### hostplants always use a target-group background and are unaffected.
###
###   kde      all presences + KDE-weighted background
###   random   all presences + uniform random background   (uncorrected control)
###   occfilt  environmentally filtered presences + the same random background
###
### occfilt corrects the presence side instead of the background side, so
### pairing it with the random background avoids correcting twice. It reuses
### the random arm's background points rather than drawing fresh ones, which
### isolates the effect of filtering the presences.
bias_arms <- c("kde", "random", "occfilt")

### KDE bias surface floor. bandwidth.nrd takes min(sd, IQR/1.34), and Quino
### records are tightly clustered, so the IQR term gives a narrow kernel
### relative to the study area. Without a floor, much of the study area has
### zero weight and can never supply a background point. The floor rescales
### the surface to a peak of 1 and adds this constant, so the flattest land
### cell keeps this share of the peak cell's chance and the background can
### reach the whole study area.
bias_floor <- 0.01

### Environmental filtering (occfilt arm), following Velazco et al. 2021.
### occfilt_env bins each layer independently, so k bins over p correlated
### predictors gives k^p boxes: at 8 bins and 9 predictors that is 134
### million boxes, far more than there are records, so nearly every record
### lands alone and nothing is filtered. Velazco et al. ran the filter on the
### first three principal components for this reason, and so does this script.
occfilt_npc   <- 3
occfilt_nbins <- c(4, 6, 8, 10, 12, 14, 16, 20)
occfilt_nsamp <- 50000   # cells sampled to fit the PCA

### Coordinate precision, applied to every raw GBIF export the script reads:
### the five hostplants and the Tracheophyta target group. The Quino records
### were filtered with the same rule before the combined CSV was built,
### because that CSV does not carry the uncertainty column.
###
### drop_missing_uncertainty = TRUE also drops records with no uncertainty
### value, so only records known to be within 300 m are kept.
###
### The target group must be filtered the same way as the presences, or the
### background represents a different sampling process from the one it is
### meant to mirror.
max_coord_uncertainty    <- 300
drop_missing_uncertainty <- TRUE

uncertainty_keep <- function(u) {
  u  <- suppressWarnings(as.numeric(u))
  ok <- !is.na(u) & u <= max_coord_uncertainty
  if (!drop_missing_uncertainty) ok <- ok | is.na(u)
  ok
}

### Target-group background is drawn from Tracheophyta localities with
### probability proportional to the number of records in a cell. That is the
### point of a target group: a cell surveyed fifty times should be fifty times
### more likely to supply a background point than a cell surveyed once. Set
### FALSE to draw uniformly from occupied target-group cells instead.
tgb_effort_weighted <- TRUE

### The five larval hostplants. Order fixes the integer codes in host_which.
host_species <- data.frame(
  code  = 1:5,
  slug  = c("plantago_erecta", "plantago_patagonica", "collinsia_concolor",
            "cordylanthus_rigidus", "sairocarpus_coulterianus"),
  file  = c("plantago_erecta.csv", "Plantago_patagonica.csv", "collinsia_concolor.csv",
            "cordylanthus_rigidus.csv", "sairocarpus_coulterianus.csv"),
  label = c("Plantago erecta", "Plantago patagonica", "Collinsia concolor",
            "Cordylanthus rigidus", "Sairocarpus coulterianus"),
  stringsAsFactors = FALSE
)

tic <- function() Sys.time()
toc <- function(t0, what) {
  message(sprintf("    %s: %.1f min", what,
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}

### Predictor stacks

other <- rast(path_other)
### otherPredictors.tif carries its own landcover band; drop it and use the
### standalone landcover.tif, which becomes a factor at point of use.
other <- other[[setdiff(names(other), "landcover")]]

landcover <- rast(path_landcover)
names(landcover) <- "landcover"

clim <- lapply(path_clim, rast)
names(clim) <- names(path_clim)

clim_vars    <- names(clim$present)
terrain_vars <- c("TRI", "heatload")
soil_vars    <- c("soil_bd", "soil_cec", "soil_ocs")
other_static <- setdiff(names(other), c(terrain_vars, soil_vars))

### Land mask from the data footprint of the predictors themselves. This is what
### keeps bias surfaces and background points off ocean cells, and it guarantees
### every retained cell has a complete predictor record.
###
### Intersected across every climate scenario, not just present, so a cell is
### only usable if it has data in all of them. This prevents holes at
### projection time if a scenario has a different footprint.
clim_ok   <- Reduce(`&`, lapply(clim, function(r) !is.na(r[[1]])))
land_mask <- !is.na(other[[1]]) & clim_ok
land_mask[land_mask == 0] <- NA
names(land_mask) <- "land"

base_ext <- ext(other)

### `host` is the combined hostplant suitability layer for the same scenario. It
### arrives cropped to its own prediction area because project_one() crops to
### the prediction area, and terra::c() requires identical extents, so conform it first.
build_stack <- function(scenario, host = NULL) {
  s <- c(other, landcover, clim[[scenario]])
  if (!is.null(host)) {
    host <- extend(crop(host, base_ext), base_ext)
    names(host) <- "hostsuit"
    s <- c(s, host)
  }
  s
}

### Predictor sets.
###
### TD is dropped from every model, butterfly and hostplant. ClimateNA defines
### it as summer minus winter mean temperature, so it is an exact linear
### combination of Tave_sm and Tave_wt. Its variance inflation factor is
### high even though no single pairwise correlation is, which is the signature
### of redundancy that correlation cannot detect. The concern is transfer:
### correlations between predictors shift under future climates, and a model
### leaning on a redundant combination transfers worse (Feng et al. 2019,
### Ecol. Evol. 9:10365).
drop_vars_all <- "TD"

### Dropped from the butterfly sets only. In the averaged partial dependence
### plots their responses were weak and unstable (they disagreed with the
### held-mean curves), and CMI largely duplicates winter precipitation. The
### hostplant models keep both.
butterfly_drop_vars <- c("Tmin_wt", "CMI")

stopifnot(all(c(drop_vars_all, butterfly_drop_vars) %in% clim_vars))  # stops if a band was renamed
model_clim_vars     <- setdiff(clim_vars, drop_vars_all)
butterfly_clim_vars <- setdiff(model_clim_vars, butterfly_drop_vars)

### Butterfly predictor sets. Host variants append "hostsuit".
predictor_sets <- list(
  reduced    = c(terrain_vars, butterfly_clim_vars),
  reduced_lc = c(terrain_vars, butterfly_clim_vars, "landcover"),
  full       = c(terrain_vars, soil_vars, other_static, butterfly_clim_vars, "landcover")
)
factor_vars <- "landcover"

### Hostplant predictors: soil + terrain + climate. No landcover, no night lights.
host_vars <- c(soil_vars, terrain_vars, model_clim_vars)

### SHAPE ignores categorical predictors, so sets differing only in landcover
### share a novelty surface.
cont_set_label <- function(set) sub("_lc$", "", set)

host_path <- function(scn) file.path(dirs$hostplants, paste0("host_max_", scn, ".tif"))

host_layer <- function(scn) {
  p <- host_path(scn)
  if (!file.exists(p)) stop("missing hostplant layer, run the host-plant section first: ", p)
  r <- rast(p)
  names(r) <- "hostsuit"
  r
}

### Occurrence helpers

### Processed lat/lon/source table (the quino file).
read_occ_csv <- function(path, template) {
  d <- read.csv(path)
  d <- d[!is.na(d$lat) & !is.na(d$lon), ]
  thin_to_cells(d$lon, d$lat, template, basename(path), nrow(d))
}

### Raw GBIF tab-delimited export (the five hostplants and the target group).
read_occ_gbif <- function(path, template) {
  d <- read.delim(path, quote = "", na.strings = c("", "NA"), stringsAsFactors = FALSE)
  n0 <- nrow(d)
  if ("occurrenceStatus" %in% names(d)) d <- d[d$occurrenceStatus == "PRESENT", ]
  d <- d[!is.na(d$decimalLatitude) & !is.na(d$decimalLongitude), ]

  if (is.finite(max_coord_uncertainty)) {
    if (!"coordinateUncertaintyInMeters" %in% names(d)) {
      warning(basename(path), " has no coordinateUncertaintyInMeters column; not filtered")
    } else {
      keep <- uncertainty_keep(d$coordinateUncertaintyInMeters)
      message(sprintf("  %s: uncertainty <= %g m kept %d of %d",
                      basename(path), max_coord_uncertainty, sum(keep), length(keep)))
      d <- d[keep, ]
    }
  }
  thin_to_cells(d$decimalLongitude, d$decimalLatitude, template, basename(path), n0)
}

### Project to EPSG:3310 and keep one record per predictor cell.
thin_to_cells <- function(lon, lat, template, tag, n0) {
  v <- vect(data.frame(lon = lon, lat = lat), geom = c("lon", "lat"), crs = "EPSG:4326")
  v <- project(v, crs_use)
  cl <- cellFromXY(template, crds(v))
  keep <- !is.na(cl) & !duplicated(cl)
  message("  ", tag, ": ", n0, " records -> ", sum(keep), " after one-per-cell thinning")
  v[keep, ]
}

study_area <- function(pts, buffer_m) {
  crop(buffer(convHull(pts), width = buffer_m), base_ext)
}

### Background helpers

kde_surface <- function(pts, sa) {
  xy <- crds(pts)
  e  <- ext(sa)
  bw <- c(MASS::bandwidth.nrd(xy[, 1]), MASS::bandwidth.nrd(xy[, 2]))
  k  <- MASS::kde2d(xy[, 1], xy[, 2], h = bw, n = 300,
                    lims = c(e$xmin, e$xmax, e$ymin, e$ymax))
  r <- rast(t(k$z[, ncol(k$z):1]), extent = e, crs = crs_use)

  ### One study-area template keeps every downstream layer on one grid and one
  ### extent, and avoids processing the full raster.
  tmpl <- mask(crop(land_mask, sa), sa)
  r <- resample(r, tmpl, method = "bilinear")
  r <- mask(r, tmpl)
  r <- clamp(r, lower = 0, values = TRUE)
  names(r) <- "bias"
  r
}

draw_background <- function(sa, n, type, bias = NULL) {
  m  <- mask(crop(land_mask, sa), sa)
  xy <- xyFromCell(m, cells(m))
  if (type == "kde") {
    w  <- terra::extract(bias, xy)[, 1]
    ok <- !is.na(w)          # zero-weight cells stay in the pool
    xy <- xy[ok, , drop = FALSE]
    w  <- w[ok]
    w  <- w / max(w) + bias_floor  # peak 1, nothing unreachable
  } else {
    w <- rep(1, nrow(xy))
  }
  n <- min(n, nrow(xy))
  sel <- sample(seq_len(nrow(xy)), n, replace = FALSE, prob = w)
  vect(xy[sel, , drop = FALSE], type = "points", crs = crs_use)
}

### Target-group background.
###
### The Tracheophyta export is 6.26 GB and ~10M rows, far too big for read.delim,
### so it is read once with data.table::fread reading only the three columns
### needed, reduced to a table of {base-grid cell, record count} on land, and
### cached. Every species then samples its own background from that cached table,
### restricted to its own MCP+50km.
tgb_cache <- file.path(dirs$studyarea, "tgb_cells.rds")

### The cache records the settings and the land-mask size it was built under,
### and rebuilds itself if any of them change, so a stale cache cannot keep
### an old footprint.
tgb_fingerprint <- function() list(
  max_coord_uncertainty    = max_coord_uncertainty,
  drop_missing_uncertainty = drop_missing_uncertainty,
  n_land                   = as.numeric(global(land_mask, "sum", na.rm = TRUE)[1, 1])
)

build_tgb_cells <- function() {
  fp <- tgb_fingerprint()
  if (file.exists(tgb_cache)) {
    cached <- readRDS(tgb_cache)
    if (identical(attr(cached, "fingerprint"), fp)) {
      message("  using cached target-group cells: ", basename(tgb_cache))
      return(cached)
    }
    message("  target-group cache is stale (uncertainty settings or land mask changed); rebuilding")
  }
  t0 <- tic()
  message("  reading Tracheophyta export (6.3 GB)")
  dt <- data.table::fread(
    tgb_file,
    select = c("decimalLatitude", "decimalLongitude", "occurrenceStatus",
               "coordinateUncertaintyInMeters"),
    quote = "", na.strings = c("", "NA"), showProgress = TRUE
  )
  ### Rename by name, not position, so this cannot depend on column order.
  data.table::setnames(dt,
    c("decimalLatitude", "decimalLongitude", "occurrenceStatus", "coordinateUncertaintyInMeters"),
    c("lat", "lon", "status", "unc"))
  dt <- dt[status == "PRESENT" & !is.na(lat) & !is.na(lon)]

  if (is.finite(max_coord_uncertainty)) {
    n1 <- nrow(dt)
    dt <- dt[uncertainty_keep(unc)]
    message(sprintf("    uncertainty <= %g m kept %d of %d target-group records",
                    max_coord_uncertainty, nrow(dt), n1))
  }

  ### Trim to the raster footprint in lon/lat before building a SpatVector, so
  ### ~10M continental records do not all get projected.
  bb <- as.vector(ext(project(as.polygons(base_ext, crs = crs(other)), "EPSG:4326")))
  dt <- dt[lon >= bb[1] & lon <= bb[2] & lat >= bb[3] & lat <= bb[4]]
  message("    ", nrow(dt), " records inside the raster footprint")

  v  <- vect(as.data.frame(dt[, .(lon, lat)]), geom = c("lon", "lat"), crs = "EPSG:4326")
  v  <- project(v, crs_use)
  cl <- cellFromXY(land_mask, crds(v))
  cl <- cl[!is.na(cl)]
  cl <- cl[!is.na(land_mask[cl][, 1])]   # on land, i.e. complete predictor record

  tab <- data.table::data.table(cell = cl)[, .(n = .N), by = cell]
  message("    ", nrow(tab), " occupied target-group cells")
  attr(tab, "fingerprint") <- fp
  saveRDS(tab, tgb_cache)
  toc(t0, "target-group cell table")
  tab
}

draw_tgb_background <- function(tgb, sa, n) {
  sa_cells <- cells(mask(land_mask, sa))
  pool <- tgb[cell %in% sa_cells]
  if (nrow(pool) < n) {
    warning("only ", nrow(pool), " target-group cells available, wanted ", n)
  }
  k <- min(n, nrow(pool))
  w <- if (tgb_effort_weighted) pool$n else rep(1, nrow(pool))
  sel <- sample(seq_len(nrow(pool)), k, replace = FALSE, prob = w)
  vect(xyFromCell(land_mask, pool$cell[sel]), type = "points", crs = crs_use)
}

### Environmental filtering of occurrences (the occfilt bias arm)

### First `npc` principal components of the given predictors over the study
### area. The PCA is fitted on a regular sample of cells rather than all of
### them, then applied to the whole raster.
###
### The filter is always built from the same predictors (the reduced set)
### regardless of which predictor set a run uses. If each set filtered on its
### own predictors, the three sets would be fitted to different presence data
### and the predictor-set comparison would be confounded.
build_pc_layers <- function(env, area, npc = occfilt_npc, nsample = occfilt_nsamp) {
  t0 <- tic()
  e <- mask(crop(env, area), area)
  s <- spatSample(e, size = nsample, method = "regular", na.rm = TRUE, warn = FALSE)
  p <- stats::prcomp(s, center = TRUE, scale. = TRUE)
  ve <- summary(p)$importance[3, npc]
  message(sprintf("  PCA on %d predictors, %d cells; PC1-%d explain %.1f%% of variance",
                  nlyr(e), nrow(s), npc, 100 * ve))
  pc <- terra::predict(e, p, index = seq_len(npc))
  names(pc) <- paste0("PC", seq_len(npc))
  toc(t0, "PCA layers")
  pc
}

### occfilt_env across several bin counts, then occfilt_select picks the one
### that best trades records retained against spatial autocorrelation.
### Returns the filtered points as a SpatVector plus the selection table.
filter_occurrences <- function(pts, pc, nbins = occfilt_nbins) {
  if (!"occfilt_select" %in% getNamespaceExports("flexsdm")) {
    stop("this flexsdm version has no occfilt_select(); update flexsdm")
  }
  xy <- crds(pts)
  d  <- data.frame(idd = seq_len(nrow(xy)), x = xy[, 1], y = xy[, 2])

  t0 <- tic()
  fl <- occfilt_env(data = d, x = "x", y = "y", id = "idd",
                    env_layer = pc, nbins = nbins)
  sel <- occfilt_select(occ_list = fl, x = "x", y = "y",
                        env_layer = pc, filter_prop = TRUE)
  toc(t0, "occfilt_env + occfilt_select")

  occ <- as.data.frame(sel$occ)
  message("  environmental filtering: ", nrow(xy), " -> ", nrow(occ), " records")
  print(as.data.frame(sel$filter_prop))

  list(pts  = vect(as.matrix(occ[, c("x", "y")]), type = "points", crs = crs_use),
       prop = as.data.frame(sel$filter_prop))
}


### Modeling helpers: down-sampled Random Forest
###
### Every model in the pipeline (five hostplants, 18 butterfly runs) is a
### down-sampled Random Forest, following Valavi et al. 2021 (Ecography 44:
### 1731-1742) and their published code:
###
###   prNum  <- as.numeric(table(training$occ)["1"])
###   spsize <- c("0" = prNum, "1" = prNum)
###   rf_dws <- randomForest(occ ~ ., data = training, ntree = 1000,
###                          sampsize = spsize, replace = TRUE)
###   pred   <- predict(predictors, rf_dws, type = "prob", index = 2)
###
### flexsdm::fit_raf exposes neither sampsize nor `...`, so this calls
### randomForest directly and evaluates each held-out fold with flexsdm::sdm_eval.

rf_ntree      <- 1000
rf_downsample <- TRUE        # FALSE = standard RF on the full bootstrap

### Threshold types and their labels:
###   max_sens_spec    maximum sensitivity + specificity      -> "maxSSS"
###   equal_sens_spec  sensitivity = specificity              -> "SESS"
###   lpt              lowest presence threshold              -> "MTP"
###   sensitivity 0.9  keeps 90% of presences                 -> "P10"
thr_types  <- c("max_sens_spec", "equal_sens_spec", "lpt", "sensitivity", sens = "0.9")
thr_labels <- c(max_sens_spec = "maxSSS", equal_sens_spec = "SESS",
                lpt = "MTP", sensitivity = "P10")
predict_cores <- 1           # >1 parallelises terra::predict

pa_table <- function(pres, bg) {
  rbind(data.frame(crds(pres), pr_ab = 1),
        data.frame(crds(bg),   pr_ab = 0))
}

### part_sblock only ever sees x, y, pr_ab, and the first env layer, so its answer
### is identical for every predictor set sharing a point set. Caching it saves
### time and, more usefully, guarantees that reduced / reduced_lc / full are
### compared on exactly the same CV folds.
.part_cache <- new.env(parent = emptyenv())

get_partition <- function(pa, env1, key) {
  if (!is.null(.part_cache[[key]])) {
    message("  reusing cached spatial blocks for '", key, "'")
    return(.part_cache[[key]])
  }
  t0 <- tic()
  p <- part_sblock(env_layer = env1, data = pa, x = "x", y = "y", pr_ab = "pr_ab",
                   n_part = n_folds, min_res_mult = 3, max_res_mult = 200,
                   num_grids = 30, prop = 0.5)
  toc(t0, "part_sblock")
  .part_cache[[key]] <- p
  p
}

### Landcover is carried as a plain numeric column everywhere and turned into a
### factor in the data frame, using the same rule at training and prediction:
### factor(as.character(round(x))). That avoids terra categorical rasters, whose
### level handling inside predict() is the easiest place for this to go wrong.
as_lc_factor <- function(x, levels = NULL) {
  v <- as.character(round(as.numeric(x)))
  if (is.null(levels)) factor(v) else factor(v, levels = levels)
}

### One down-sampled forest. The seed is derived from the label so every run is
### reproducible no matter what order the runs happen in.
fit_rf_ds <- function(df, vars, seed) {
  y <- factor(df$pr_ab, levels = c(0, 1))
  args <- list(x = df[, vars, drop = FALSE], y = y, ntree = rf_ntree,
               replace = TRUE, importance = TRUE)
  if (rf_downsample) {
    ### Equal draws of each class per tree. min() only matters in the unusual case
    ### of fewer background than presences, where both classes get the smaller n.
    s <- min(sum(y == "1"), sum(y == "0"))
    args$sampsize <- c("0" = s, "1" = s)
  }
  set.seed(seed)
  do.call(randomForest::randomForest, args)
}

label_seed <- function(label) sum(utf8ToInt(label)) * 1000L

### Per-fold evaluation on held-out data, then a summary in the same shape as
### flexsdm's performance table: one row per threshold type, <metric>_mean and
### <metric>_sd columns, and thr_value averaged across folds.
###
### sdm_eval()'s `threshold` column is the threshold name
### ("max_sens_spec"); the number is `thr_value`. Binarise with thr_value.
summarise_folds <- function(pf) {
  keep_out <- c("thr_value", "n_presences", "n_absences", ".part")
  metric_cols <- setdiff(names(pf)[vapply(pf, is.numeric, logical(1))], keep_out)
  res <- do.call(rbind, lapply(split(pf, pf$threshold), function(g) {
    th  <- g$threshold[1]
    out <- data.frame(model = if (rf_downsample) "rf_downsampled" else "rf",
                      threshold = th,
                      threshold_label = if (th %in% names(thr_labels)) thr_labels[[th]] else th,
                      thr_value = mean(g$thr_value, na.rm = TRUE),
                      n_presences = sum(g$n_presences),
                      n_absences = sum(g$n_absences),
                      n_folds = nrow(g))
    for (m in metric_cols) {
      out[[paste0(m, "_mean")]] <- mean(g[[m]], na.rm = TRUE)
      out[[paste0(m, "_sd")]]   <- stats::sd(g[[m]], na.rm = TRUE)
    }
    out
  }))
  ### Order rows maxSSS, SESS, MTP, P10 rather than alphabetically.
  res <- res[order(match(res$threshold, names(thr_labels))), ]
  row.names(res) <- NULL
  res
}

### Variable importance, scaled and unscaled, in one table.
###
### randomForest::importance() defaults to scale = TRUE, which divides each
### predictor's mean accuracy drop by its standard error across trees. That
### turns the score into something like a z-value, and it can reorder
### predictors (Strobl & Zeileis 2008): a small but consistent effect
### outranks a large but variable one. So the unscaled
### values (`*_unsc`, the raw mean decrease in accuracy) are written too and
### are what the figures use.
###
### Columns: X0 / X1 are the background and presence classes, and X1 is the
### one to read for a presence-background model. MeanDecreaseGini is unaffected
### by scaling, so it appears once.
importance_table <- function(m, label) {
  is <- randomForest::importance(m, scale = TRUE)
  iu <- randomForest::importance(m, scale = FALSE)
  iu <- iu[rownames(is), setdiff(colnames(iu), "MeanDecreaseGini"), drop = FALSE]
  colnames(iu) <- paste0(colnames(iu), "_unsc")
  data.frame(run = label, variable = rownames(is), is, iu, row.names = NULL)
}

fit_one <- function(pa, stack_present, vars, label, part_key) {
  message("Fitting ", label)

  env  <- stack_present[[vars]]
  f_in <- intersect(factor_vars, vars)

  ### part_sblock returns only pr_ab, x, y, and .part. Its last step is
  ### dplyr::select(-names(env_layer)) followed by a hard colnames() assignment,
  ### so anything extracted beforehand is dropped. Partition first, extract
  ### second.
  part <- get_partition(pa, env[[1]], part_key)
  d <- as.data.frame(part$part)

  d <- as.data.frame(sdm_extract(data = d, x = "x", y = "y", env_layer = env,
                                 filter_na = TRUE))
  stopifnot(all(vars %in% names(d)), ".part" %in% names(d))

  lev_train <- NULL
  if (length(f_in)) {
    d[[f_in]] <- as_lc_factor(d[[f_in]])
    lev_train <- levels(d[[f_in]])
  }
  d$pr_ab <- as.integer(d$pr_ab)

  seed  <- label_seed(label)
  folds <- sort(unique(d$.part))
  t0    <- tic()

  fold_perf <- list()
  for (f in folds) {
    tr <- d[d$.part != f, , drop = FALSE]
    te <- d[d$.part == f, , drop = FALSE]
    te_p <- te[te$pr_ab == 1, vars, drop = FALSE]
    te_a <- te[te$pr_ab == 0, vars, drop = FALSE]
    if (!nrow(te_p) || !nrow(te_a)) {
      warning(label, ": fold ", f, " has no presences or no background; skipped")
      next
    }
    m <- fit_rf_ds(tr, vars, seed + f)
    pp <- predict(m, te_p, type = "prob")[, "1"]
    pa_ <- predict(m, te_a, type = "prob")[, "1"]
    e <- as.data.frame(sdm_eval(p = pp, a = pa_, thr = thr_types))
    e$.part <- f
    fold_perf[[as.character(f)]] <- e
  }
  pf <- do.call(rbind, fold_perf)
  perf <- summarise_folds(pf)

  ### Final model on all data, same down-sampling, used for every projection.
  m_full <- fit_rf_ds(d, vars, seed)
  toc(t0, sprintf("%d-fold CV + final model", length(folds)))

  b <- perf[perf$threshold == "max_sens_spec", ]
  message(sprintf("    Boyce %.3f   AUC %.3f   TSS %.3f   (CV mean, max_sens_spec thr %.3f)",
                  b$BOYCE_mean, b$AUC_mean, b$TSS_mean, b$thr_value))

  imp <- importance_table(m_full, label)

  ### One row per run, one column per threshold, for quick lookup when
  ### binarising: run, maxSSS, SESS, MTP, P10.
  thr <- data.frame(run = label,
                    as.list(setNames(perf$thr_value, perf$threshold_label)),
                    check.names = FALSE)

  list(model = m_full, data = d, block = part$best_part_info, importance = imp,
       performance = perf, performance_folds = cbind(run = label, pf),
       thresholds = thr,
       vars = vars, factors = f_in, lev_train = lev_train, label = label)
}

### terra::predict hands this a data.frame of cell values. Landcover arrives as
### numbers and is converted with the training levels; any class the model never
### saw becomes NA for that cell rather than an error.
rf_predict_fun <- function(model, data, lev = NULL, fvar = NULL, ...) {
  out <- rep(NA_real_, nrow(data))
  ok  <- rep(TRUE, nrow(data))
  if (!is.null(fvar)) {
    data[[fvar]] <- as_lc_factor(data[[fvar]], levels = lev)
    ok <- !is.na(data[[fvar]])
  }
  if (any(ok)) {
    out[ok] <- stats::predict(model, data[ok, , drop = FALSE], type = "prob")[, "1"]
  }
  out
}

project_one <- function(fitted, stack_scn, area, out_path) {
  if (resume && file.exists(out_path)) {
    message("    skip (exists): ", basename(out_path))
    return(invisible(rast(out_path)))
  }
  t0  <- tic()
  env <- mask(crop(stack_scn[[fitted$vars]], area), area)
  fv  <- if (length(fitted$factors)) fitted$factors else NULL
  r <- terra::predict(env, fitted$model, fun = rf_predict_fun,
                      lev = fitted$lev_train, fvar = fv,
                      na.rm = TRUE, cores = predict_cores, cpkgs = "randomForest")
  names(r) <- "suitability"
  writeRaster(r, out_path, overwrite = TRUE, gdal = gdal_opt)
  toc(t0, paste("predict", basename(out_path)))
  invisible(r)
}

### quino_shape.R needs the training frame, the predictor list, and which of them
### were categorical, so the whole fit object is saved rather than just $model.
save_fit <- function(fitted, label) {
  saveRDS(fitted, file.path(dirs$models, paste0("rf_", label, ".rds")))
}

### =====================================================================
### 2. Host plants
### =====================================================================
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
###     the combined layer has a value everywhere Quino is modelled
###
### The combined layer is the per-cell maximum of the five suitability
### surfaces, cropped to the Quino extent:
###   host_max_<scenario>.tif    the highest suitability
###   host_which_<scenario>.tif  which species gave it, coded 1 to 5 (see
###                              summary/host_species.csv)

### resume = FALSE regenerates every hostplant surface, which any change to
### host_vars requires, since saved rasters would otherwise be skipped. Set
### TRUE only to resume an interrupted run.
resume <- FALSE

set.seed(20260919)

### 2.1 Quino study area (needed as a prediction floor for every species)

message("Reading quino occurrences (for the study area only)")
quino_pts <- read_occ_csv(occ_quino, land_mask)
quino_sa  <- study_area(quino_pts, buffer_m)
writeVector(quino_sa, file.path(dirs$studyarea, "quino_mcp50km.gpkg"), overwrite = TRUE)

### 2.2 Target-group cell table (read once, cached)

message("\nBuilding target-group background pool")
tgb <- build_tgb_cells()

### 2.3 One model per hostplant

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

### 2.4 Combined hostplant layer: per-pixel maximum across the five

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
message("Next: Quino models")
print(share)

### =====================================================================
### 3. Quino
### =====================================================================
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

message("Reading quino occurrences")
quino_pts <- read_occ_csv(occ_quino, land_mask)
quino_sa  <- study_area(quino_pts, buffer_m)
writeVector(quino_sa, file.path(dirs$studyarea, "quino_mcp50km.gpkg"), overwrite = TRUE)

### The presences the models see: one record per 300 m cell, as
### thin_to_cells() leaves them. Saved so the exact training points can be
### mapped or checked outside R.
thin_dir <- file.path(root, "occurrences", "thinned_shp")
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

message("\nDone. ", nrow(runs), " quino runs, ",
        nrow(runs) * length(scenarios), " predictions.")
message("Presences per arm: kde/random ", nrow(crds(quino_pts)),
        ", occfilt ", nrow(crds(filt$pts)))
message("Next: quino_shape.R")
