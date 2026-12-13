# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# genomic_offset_future_climate.R. Genomic offset per individual and per
# locality under three future climate scenarios (SSP2-4.5, SSP3-7.0, and
# SSP5-8.5, 2071 to 2100), from the redundancy analysis fitted in
# gea_rda_lfmm.R, eigenvalue-weighted over the constrained axes, for the
# conditioned and unconditioned models, and an unweighted offset for the
# conditioned model.
#
# Inputs:  $OUT_DIR/GEA/quino_gea.rds (the saved RDA fit, from gea_rda_lfmm.R);
#          $METADATA (sample coordinates and location_ID);
#          $CLIMATE_DIR/climatena_300m_reduced.tif (present-day predictors);
#          $CLIMATE_DIR/ssp245_2071-2100.tif, ssp370_2071-2100.tif, and
#          ssp585_2071-2100.tif (future climate)
# Outputs: $OUT_DIR/offset/offset_by_individual.csv,
#          $OUT_DIR/offset/offset_by_locality.csv
# Usage:   Rscript genomic_offset_future_climate.R

### RDA rather than gradient forest, because the offset then derives from the
### same model as the association test: an individual's position in the
### constrained ordination is its standardized predictor vector times the
### canonical coefficients, and substituting future predictors gives where the
### same genotype would sit under future climate. The distance between the two
### positions is the offset.
### Squared displacements are summed across constrained axes, each weighted
### by its share of the constrained variance, after Capblancq and Forester
### (2021), so an axis that captures most of the genotype-environment
### relationship counts for more than a trailing axis that captures little.
### With unequal eigenvalues the weighted and unweighted sums rank individuals
### differently, and the offset is read for its ranking, so both are computed
### and their correlation is printed. The weighted version is the default.
### Each model uses its own eigenvalues. Two ordinations are fitted, one
### unconditioned and one conditioned on genotype principal components, and
### their eigenvalue proportions differ. The offset of each is weighted by that
### model's own proportions, taken from the fit by name. The axis count is
### shared between the two models; genomic_offset_common.R explains the choice.
### Scaling: the RDA was fitted on predictors standardized within the
### sample, so future values must be standardized on the same center and
### scale. Restandardizing the future layers would erase the shift the offset
### is meant to measure.

suppressPackageStartupMessages({library(terra)})
### genomic_offset_common.R holds the shared offset weighting, placement, and
### distance functions and sits beside this script.
script_dir <- function() {
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else getwd()
}
REPO        <- script_dir()
DATA_DIR    <- Sys.getenv("DATA_DIR", file.path(REPO, "data"))
OUT_DIR     <- Sys.getenv("OUT_DIR",  file.path(REPO, "results"))
METADATA    <- Sys.getenv("METADATA", file.path(DATA_DIR, "sample_metadata.csv"))
CLIMATE_DIR <- Sys.getenv("CLIMATE_DIR", file.path(DATA_DIR, "climate"))
source(file.path(REPO, "genomic_offset_common.R"))

RDS <- file.path(OUT_DIR, "GEA", "quino_gea.rds")
META_CSV <- METADATA
OUT <- file.path(OUT_DIR, "offset")
PRED_PRESENT <- file.path(CLIMATE_DIR, "climatena_300m_reduced.tif")
SCENARIOS <- c(ssp245 = file.path(CLIMATE_DIR, "ssp245_2071-2100.tif"),
               ssp370 = file.path(CLIMATE_DIR, "ssp370_2071-2100.tif"),
               ssp585 = file.path(CLIMATE_DIR, "ssp585_2071-2100.tif"))

USE <- c(continentality = "Normal_1991_2020_TD",
         temp_winter    = "Normal_1991_2020_Tave_wt",
         temp_summer    = "Normal_1991_2020_Tave_sm",
         precip_winter  = "Normal_1991_2020_PPT_wt",
         precip_summer  = "Normal_1991_2020_PPT_sm",
         EVI_median     = "EVI",
         heatload       = "heatload_unmasked")
CLIMATE_MAP <- c(continentality = "TD", temp_winter = "Tave_wt", temp_summer = "Tave_sm",
                 precip_winter = "PPT_wt", precip_summer = "PPT_sm")

dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

stopifnot(file.exists(RDS))
gea <- readRDS(RDS)
cat("individuals:", length(gea$samples), "\n")
cat("loci in the association set:", length(gea$loci), "\n")
cat("RDA adjusted R2, unconditioned:", round(gea$rda_r2$adj.r.squared, 5), "\n")
cat("RDA adjusted R2, conditioned:  ", round(gea$part_r2$adj.r.squared, 5), "\n")
if (is.na(gea$part_r2$adj.r.squared) || gea$part_r2$adj.r.squared < 0.005) {
  cat("\nNOTE: the conditioned model explains almost no variance. Offset from it\n")
  cat("should be read as an absence of detectable local adaptation rather than\n")
  cat("as a projection of risk.\n")
}

### Predictors

stopifnot(file.exists(PRED_PRESENT))
present <- rast(PRED_PRESENT)[[USE]]
names(present) <- names(USE)

build_future <- function(f) {
  stopifnot(file.exists(f))
  proj <- rast(f)
  stopifnot(all(CLIMATE_MAP %in% names(proj)))
  clim <- proj[[CLIMATE_MAP]]; names(clim) <- names(CLIMATE_MAP)
  static <- present[[setdiff(names(USE), names(CLIMATE_MAP))]]
  fut <- c(clim, static)[[names(USE)]]
  stopifnot(compareGeom(fut, present, stopOnError = FALSE))
  fut
}

meta <- read.csv(META_CSV, stringsAsFactors = FALSE)
meta$sample <- trimws(meta$sample)
meta <- meta[match(gea$samples, meta$sample), ]
stopifnot(identical(meta$sample, gea$samples))
pts <- terra::project(vect(meta, geom = c("lon", "lat"), crs = "EPSG:4326", keepgeom = TRUE),
                      crs(present))

env_now <- terra::extract(present, pts)[, -1]
### The center and scale of the present-day predictors at the sampled
### individuals, which the RDA was fitted on, so the future values are put on
### the same footing.
ctr <- colMeans(env_now); sdv <- apply(env_now, 2, sd)
Z_present <- as.data.frame(scale(env_now, center = ctr, scale = sdv))
rownames(Z_present) <- gea$samples

### Offset

offset_from <- function(B, env_now, env_then, naxes, w) {
  P1 <- rda_position(B, env_now,  naxes)
  P2 <- rda_position(B, env_then, naxes)
  weighted_offset(P1, P2, w)
}

naxes   <- offset_axis_count(gea)
w_cond  <- offset_axis_weights(gea, "conditioned",   naxes)
w_unc   <- offset_axis_weights(gea, "unconditioned", naxes)
w_equal <- rep(1, naxes)
cat("\nconstrained axes used:", naxes, "(from the conditioned by-axis test,",
    "applied to both models)\n")
cat("conditioned weights:  ", paste(round(w_cond, 4), collapse = ", "), "\n")
cat("unconditioned weights:", paste(round(w_unc,  4), collapse = ", "), "\n")

res <- data.frame(sample = gea$samples, location_ID = meta$location_ID,
                  lat = meta$lat, lon = meta$lon, stringsAsFactors = FALSE)
for (S in names(SCENARIOS)) {
  fut <- build_future(SCENARIOS[[S]])
  env_then <- terra::extract(fut, pts)[, -1]
  Z_future <- as.data.frame(scale(env_then, center = ctr, scale = sdv))
  res[[paste0("offset_", S)]]           <- offset_from(offset_coefficients(gea, "conditioned"),
                                                      Z_present, Z_future, naxes, w_cond)
  res[[paste0("offset_", S, "_equal")]]  <- offset_from(offset_coefficients(gea, "conditioned"),
                                                      Z_present, Z_future, naxes, w_equal)
  res[[paste0("offset_", S, "_uncond")]] <- offset_from(offset_coefficients(gea, "unconditioned"),
                                                      Z_present, Z_future, naxes, w_unc)
}
write.csv(res, file.path(OUT, "offset_by_individual.csv"), row.names = FALSE)

### Weighted against unweighted offset, per scenario
cat("\nWeighted against unweighted offset\n")
for (S in names(SCENARIOS)) {
  a <- res[[paste0("offset_", S)]]; b <- res[[paste0("offset_", S, "_equal")]]
  cat(sprintf("  %s: correlation %.4f, rank correlation %.4f, mean %.4f against %.4f\n",
              S, cor(a, b), cor(a, b, method = "spearman"), mean(a), mean(b)))
}

num <- grep("^offset_", names(res), value = TRUE)
loc <- aggregate(res[num], by = list(location_ID = res$location_ID), FUN = mean)
write.csv(loc, file.path(OUT, "offset_by_locality.csv"), row.names = FALSE)

cat("\nOffset by locality, eigenvalue weighted\n")
main <- paste0("offset_", names(SCENARIOS)[1])
print(loc[order(-loc[[main]]), c("location_ID", num[num %in% paste0("offset_", names(SCENARIOS))])],
      row.names = FALSE)
cat("\nWrote", file.path(OUT, "offset_by_individual.csv"), "and offset_by_locality.csv\n")
