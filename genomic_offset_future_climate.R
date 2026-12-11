### Author: Zachary G. MacDonald (zmacdona@ucr.edu)
### Claude (Anthropic) was used to standardize and format this script.

###  genomic_offset_future_climate.R. Genomic offset for Quino, from the redundancy analysis fitted
### in gea_rda_lfmm.R.
### RDA rather than gradient forest, because the offset then derives from the
### same model as the association test: an individual's position in the
### constrained ordination is its standardised predictor vector times the
### canonical coefficients, and substituting future predictors gives where the
### same genotype would sit under future climate. The distance between the two
### positions is the offset.
### ------------------------------------------------------------------
### THE AXIS WEIGHTING. Squared displacements are not summed across
### constrained axes with equal weight. Each axis is weighted by its share of
### the constrained variance, after Capblancq and Forester, so an axis that
### captures most of the genotype-environment relationship counts for more
### than a trailing axis that captures little. With unequal eigenvalues the
### weighted and unweighted sums rank individuals differently, which is what
### the offset is read for, so both are computed and their correlation is
### printed. If they agree, nothing rests on the choice; if they do not, the
### weighted version is the defensible default and the disagreement belongs in
### the methods.
### EACH MODEL USES ITS OWN EIGENVALUES. Two ordinations are fitted, one
### unconditioned and one conditioned on genetic principal components, and
### their eigenvalue proportions differ. The offset of each is weighted by that
### model's own proportions, taken from the fit by name. The axis count is
### shared between the two models and is a choice rather than a derivation;
### offset_common.R sets out why.
### ------------------------------------------------------------------
### Scaling note: the RDA was fitted on predictors standardised within the
### sample, so future values must be standardised on the SAME centre and
### scale. Restandardising the future layers would erase exactly the shift the
### offset is meant to measure.
### Usage: Rscript genomic_offset_future_climate.R GEA_RDS META_CSV OUT_DIR [PRESENT_TIF] [SCENARIO=FILE...]

suppressPackageStartupMessages({library(terra)})
### offset_common.R holds the shared offset weighting, placement, and distance
### and sits beside this script. Set SCRIPT_DIR if it is kept elsewhere.
SCRIPT_DIR <- local({
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(sub("^--file=", "", a[1])) else "."
})
source(file.path(Sys.getenv("SCRIPT_DIR", SCRIPT_DIR), "offset_common.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("usage: genomic_offset_future_climate.R GEA_RDS META_CSV OUT_DIR [PRESENT_TIF] [name=file ...]")
RDS <- args[1]; META_CSV <- args[2]; OUT_DIR <- args[3]
BASE <- Sys.getenv("BASE", "..")
SDM_DIR <- Sys.getenv("SDM_DIR", "../sdm")
PRED_PRESENT <- if (length(args) >= 4) args[4] else
  file.path(SDM_DIR, "ccgp/predictors/final_predictors/climatena_300m_reduced.tif")
rest <- if (length(args) > 4) args[5:length(args)] else c(
  paste0("ssp245=", file.path(SDM_DIR, "climatena_data/ssp245_2071-2100.tif")),
  paste0("ssp370=", file.path(SDM_DIR, "climatena_data/ssp370_2071-2100.tif")),
  paste0("ssp585=", file.path(SDM_DIR, "climatena_data/ssp585_2071-2100.tif")))
SCENARIOS <- setNames(sub("^[^=]+=", "", rest), sub("=.*$", "", rest))

USE <- c(continentality = "Normal_1991_2020_TD",
         temp_winter    = "Normal_1991_2020_Tave_wt",
         temp_summer    = "Normal_1991_2020_Tave_sm",
         precip_winter  = "Normal_1991_2020_PPT_wt",
         precip_summer  = "Normal_1991_2020_PPT_sm",
         EVI_median     = "EVI",
         heatload       = "heatload_unmasked")
CLIMATE_MAP <- c(continentality = "TD", temp_winter = "Tave_wt", temp_summer = "Tave_sm",
                 precip_winter = "PPT_wt", precip_summer = "PPT_sm")

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
set.seed(1)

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

### PREDICTORS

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
### The centre and scale the RDA was fitted on, recovered from the stored
### standardised predictors so the future values are put on the same footing.
ctr <- colMeans(env_now); sdv <- apply(env_now, 2, sd)
Z_present <- as.data.frame(scale(env_now, center = ctr, scale = sdv))
rownames(Z_present) <- gea$samples

### OFFSET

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
write.csv(res, file.path(OUT_DIR, "offset_by_individual.csv"), row.names = FALSE)

### Does the weighting change the answer?
cat("\n=== weighted against unweighted offset ===\n")
for (S in names(SCENARIOS)) {
  a <- res[[paste0("offset_", S)]]; b <- res[[paste0("offset_", S, "_equal")]]
  cat(sprintf("  %s: correlation %.4f, rank correlation %.4f, mean %.4f against %.4f\n",
              S, cor(a, b), cor(a, b, method = "spearman"), mean(a), mean(b)))
}

num <- grep("^offset_", names(res), value = TRUE)
loc <- aggregate(res[num], by = list(location_ID = res$location_ID), FUN = mean)
write.csv(loc, file.path(OUT_DIR, "offset_by_locality.csv"), row.names = FALSE)

cat("\n=== offset by locality, eigenvalue weighted ===\n")
main <- paste0("offset_", names(SCENARIOS)[1])
print(loc[order(-loc[[main]]), c("location_ID", num[num %in% paste0("offset_", names(SCENARIOS))])],
      row.names = FALSE)
cat("\nThe difference between the conditioned and unconditioned offset is the\n")
cat("portion of the projected change that tracks neutral structure rather than\n")
cat("the environment.\n")
cat("\nWrote", file.path(OUT_DIR, "offset_by_individual.csv"), "and offset_by_locality.csv\n")
