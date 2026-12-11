###  genomic_offset_future_climate.R. Genomic offset for Quino, from the redundancy analysis fitted
### in gea_rda_lfmm.R.
### RDA rather than gradient forest, because the offset then derives from the
### same model as the association test: an individual's position in the
### constrained ordination is its standardised predictor vector times the
### canonical coefficients, and substituting future predictors gives where the
### same genotype would sit under future climate. The distance between the two
### positions is the offset.
### ------------------------------------------------------------------
### THE AXIS WEIGHTING
### Squared displacements are not summed across constrained axes with equal
### weight. Capblancq and
### Forester weight each axis by its share of the constrained variance, so an
### axis that captures most of the genotype-environment relationship counts for
### more than a trailing axis that captures little. With unequal eigenvalues
### the two give different rankings of individuals, which is what the offset is
### read for.
### BOTH ARE COMPUTED HERE, and the eigenvalue-weighted version is the one
### reported first, because it is what the method's authors specify. The
### unweighted version is kept beside it so the difference is visible rather
### than assumed, and the correlation between them is printed. If they agree,
### nothing rests on the choice; if they do not, the weighted one is the
### defensible default and the disagreement belongs in the methods.
### ------------------------------------------------------------------
### Scaling note: the RDA was fitted on predictors standardised within the
### sample, so future values must be standardised on the SAME centre and
### scale. Restandardising the future layers would erase exactly the shift the
### offset is meant to measure.
### Usage: Rscript genomic_offset_future_climate.R GEA_RDS META_CSV OUT_DIR [PRESENT_TIF] [SCENARIO=FILE...]

suppressPackageStartupMessages({library(terra)})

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

### Axis weights: each constrained axis's share of the constrained variance.
axis_weights <- function(g, naxes) {
  ev <- NULL
  if (!is.null(g$eig_prop) && !all(is.na(g$eig_prop))) ev <- as.numeric(g$eig_prop)
  if (is.null(ev) || length(ev) < naxes) return(rep(1, naxes))
  w <- ev[seq_len(naxes)]
  if (all(is.finite(w)) && sum(w) > 0) w / sum(w) else rep(1, naxes)
}

offset_from <- function(B, env_now, env_then, naxes, w) {
  keep <- intersect(rownames(B), colnames(env_now))
  P1 <- as.matrix(env_now[, keep, drop = FALSE])  %*% B[keep, seq_len(naxes), drop = FALSE]
  P2 <- as.matrix(env_then[, keep, drop = FALSE]) %*% B[keep, seq_len(naxes), drop = FALSE]
  d2 <- (P2 - P1)^2
  sqrt(as.numeric(d2 %*% w))
}

naxes <- sum(gea$part_axis[["Pr(>F)"]] < 0.05, na.rm = TRUE)
if (naxes < 1) {
  cat("\nNo constrained axis is significant. Using the first axis only, and\n")
  cat("noting that the offset rests on a relationship not distinguishable from\n")
  cat("chance.\n")
  naxes <- 1
}
naxes <- min(naxes, ncol(gea$coef_part))
w_eig <- axis_weights(gea, naxes)
w_equal <- rep(1, naxes)
### the unconditioned model's own weights, from genomic_offset_axis_weights.R
WFILE <- file.path(BASE, "outputs/v2/offset_corrected/offset_axis_weights.rds")
if (file.exists(WFILE)) {
  wobj  <- readRDS(WFILE)
  w_unc <- as.numeric(wobj$unconditioned)[seq_len(naxes)]
} else if (!is.null(gea$eig_prop_full) && !any(is.na(gea$eig_prop_full))) {
  ### The fit carries the unconditioned model's own axis proportions, so the
  ### weights can be taken straight from it. This is what the weights file
  ### holds, and it is what lets this script run before the refit.
  w_unc <- as.numeric(gea$eig_prop_full)[seq_len(naxes)]
} else {
  stop("the unconditioned axis weights are available neither from ", WFILE,
       " nor from the fit's eig_prop_full. Using the conditioned weights for ",
       "the unconditioned model is the error this guard exists to prevent.")
}
w_unc <- w_unc / sum(w_unc)
cat("unconditioned weights:", paste(round(w_unc, 4), collapse = ", "), "\n")
cat("\nconstrained axes used:", naxes, "\n")
cat("eigenvalue weights:", paste(round(w_eig, 4), collapse = ", "), "\n")

res <- data.frame(sample = gea$samples, location_ID = meta$location_ID,
                  lat = meta$lat, lon = meta$lon, stringsAsFactors = FALSE)
for (S in names(SCENARIOS)) {
  fut <- build_future(SCENARIOS[[S]])
  env_then <- terra::extract(fut, pts)[, -1]
  Z_future <- as.data.frame(scale(env_then, center = ctr, scale = sdv))
  res[[paste0("offset_", S)]]          <- offset_from(gea$coef_part, Z_present, Z_future, naxes, w_eig)
  res[[paste0("offset_", S, "_equal")]] <- offset_from(gea$coef_part, Z_present, Z_future, naxes, w_equal)
  ### The unconditioned variant must use the UNCONDITIONED model's own axis
  ### weights. It used w_eig, which is the conditioned fit's, because 11 never
  ### saved the unconditioned eigenvalues. genomic_offset_axis_weights.R refits and saves them; this
  ### stops rather than silently reusing the wrong weights if that file is
  ### absent, which is how the mistake went unnoticed.
  res[[paste0("offset_", S, "_uncond")]] <- offset_from(gea$coef_full, Z_present, Z_future, naxes, w_unc)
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
