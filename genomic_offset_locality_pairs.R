# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# genomic_offset_locality_pairs.R. Two figure inputs: the offset between
# every pair of sampled localities under the conditioned and unconditioned RDA
# models, and the position of every locality and translocation site on the
# first four constrained axes, both raw and scaled so that Euclidean distance
# equals the offset.
#
# Inputs:  $SITES_FILE (translocation sites: site, lat, lon; withheld);
#          $OUT_DIR/GEA/quino_gea.rds (from gea_rda_lfmm.R);
#          $OUT_DIR/offset/offset_by_individual.csv (from
#          genomic_offset_future_climate.R);
#          $OUT_DIR/translocation_offset/translocation_offset.csv (from
#          genomic_offset_translocations.R);
#          <repo>/inputs/locality_elevations.tsv;
#          $METADATA; $CLIMATE_DIR/climatena_300m_reduced.tif and
#          $CLIMATE_DIR/ssp245_2071-2100.tif, ssp370_2071-2100.tif, and
#          ssp585_2071-2100.tif
# Outputs: $OUT_DIR/locality_pair_offset/rda_site_positions.csv,
#          $OUT_DIR/locality_pair_offset/locality_pair_offsets.csv,
#          $OUT_DIR/locality_pair_offset/locality_pair_offset_README.md
# Usage:   Rscript genomic_offset_locality_pairs.R

### Positions are built from the canonical coefficients, which is what the
### offset calculation itself uses, so no refitting is needed. The script stops
### unless it reproduces the conditioned model's climate offsets written by
### genomic_offset_future_climate.R and the translocation offsets written by
### genomic_offset_translocations.R.
###
### A site's position on constrained axis j is its standardized predictor
### vector times the canonical coefficients: P = Z B[, j]. The offset is not
### the plain distance between two such positions. It is weighted by each
### axis's share of the constrained variance:
###     offset = sqrt( sum_j w_j (P1_j - P2_j)^2 )
### so the weights live in the distance, not in the coordinates. A figure
### plotting the raw coordinates and measuring distances off the page would
### therefore not reproduce the offsets.
###
### Both forms are written. The raw columns RDA1 to RDA4 are the positions as
### the model gives them. The scaled columns RDA1_w to RDA4_w are each
### multiplied by sqrt(w_j), which makes plain Euclidean distance on them
### identically equal to the offset, because
###     sum_j w_j (a_j - b_j)^2 = sum_j (sqrt(w_j) a_j - sqrt(w_j) b_j)^2
### Use the raw columns to show the ordination and the scaled columns for any
### distance read off it.
###
### Each model is weighted by its own eigenvalues, so the positions and the
### pair offsets are written once per model and the weights differ between
### them. genomic_offset_common.R sets out the weighting and why the axis
### count is shared.
###
### Translocation sites and sampled localities are separate rows. The rows
### named for the source and recipient sites are the sites themselves; the rows
### named by location identifier are the localities where individuals were
### sampled. A source site and the locality nearest it are close but not
### identical, and the site rows are what the translocation offsets use.

suppressPackageStartupMessages({library(terra)})
### genomic_offset_common.R holds the shared offset weighting, placement, and
### distance and sits beside this script.
script_dir <- function() {
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else getwd()
}
REPO        <- script_dir()
DATA_DIR    <- Sys.getenv("DATA_DIR", file.path(REPO, "data"))
OUT_DIR     <- Sys.getenv("OUT_DIR",  file.path(REPO, "results"))
METADATA    <- Sys.getenv("METADATA", file.path(DATA_DIR, "sample_metadata.csv"))
CLIMATE_DIR <- Sys.getenv("CLIMATE_DIR", file.path(DATA_DIR, "climate"))
SITES_FILE  <- Sys.getenv("SITES_FILE", file.path(DATA_DIR, "translocation_sites.csv"))
source(file.path(REPO, "genomic_offset_common.R"))
OUT <- file.path(OUT_DIR, "locality_pair_offset")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

PRESENT <- file.path(CLIMATE_DIR, "climatena_300m_reduced.tif")
SCEN <- c(ssp245 = file.path(CLIMATE_DIR, "ssp245_2071-2100.tif"),
          ssp370 = file.path(CLIMATE_DIR, "ssp370_2071-2100.tif"),
          ssp585 = file.path(CLIMATE_DIR, "ssp585_2071-2100.tif"))
USE <- c(continentality = "Normal_1991_2020_TD", temp_winter = "Normal_1991_2020_Tave_wt",
         temp_summer = "Normal_1991_2020_Tave_sm", precip_winter = "Normal_1991_2020_PPT_wt",
         precip_summer = "Normal_1991_2020_PPT_sm", EVI_median = "EVI",
         heatload = "heatload_unmasked")
CMAP <- c(continentality = "TD", temp_winter = "Tave_wt", temp_summer = "Tave_sm",
          precip_winter = "PPT_wt", precip_summer = "PPT_sm")
NAX <- 4
### The latitude separating Riverside County from San Diego County. It is
### withheld with the coordinates and supplied as the LAT_CUT environment
### variable.
LAT_CUT <- as.numeric(Sys.getenv("LAT_CUT", NA))
if (is.na(LAT_CUT)) stop("set LAT_CUT, the latitude separating the two counties")
### The label each model carries in the output files, in the order written.
MODEL_NAMES <- c(conditioned = "conditioned_PC1_3", unconditioned = "unconditioned")

### the translocation sites, WGS84. The coordinates are withheld from the
### public repository because they locate an endangered species. This reads
### the columns site, lat, and lon from the file genomic_offset_translocations.R
### reads.
SITES <- read.csv(SITES_FILE, stringsAsFactors = FALSE)[, c("site", "lat", "lon")]

### the fit, and genomic_offset_future_climate.R's standardization

gea <- readRDS(file.path(OUT_DIR, "GEA/quino_gea.rds"))
present <- rast(PRESENT)[[USE]]; names(present) <- names(USE)
meta <- read.csv(METADATA, stringsAsFactors = FALSE)
meta$sample <- trimws(meta$sample); meta <- meta[match(gea$samples, meta$sample), ]
stopifnot(identical(meta$sample, gea$samples))
ptsI <- terra::project(vect(meta, geom = c("lon", "lat"), crs = "EPSG:4326", keepgeom = TRUE),
                       crs(present))
env_ind <- terra::extract(present, ptsI)[, -1]
ctr <- colMeans(env_ind); sdv <- apply(env_ind, 2, sd)
Zi <- scale(env_ind, center = ctr, scale = sdv)

stopifnot(offset_axis_count(gea) == NAX)
### One entry per model: its coefficients, its own axis weights, and the square
### roots of those weights, which are what the scaled position columns use.
MODELS <- setNames(lapply(names(MODEL_NAMES), function(m)
  list(B = offset_coefficients(gea, m),
       W = offset_axis_weights(gea, m, NAX))), MODEL_NAMES)
for (mn in names(MODELS))
  cat(sprintf("%-18s axes %d, weights %s\n", mn, NAX,
              paste(round(MODELS[[mn]]$W, 6), collapse = ", ")))

### the climate offsets written by genomic_offset_future_climate.R must be
### reproduced
chk <- read.csv(file.path(OUT_DIR, "offset/offset_by_individual.csv"), stringsAsFactors = FALSE)
chk <- chk[match(gea$samples, chk$sample), ]
W_COND <- MODELS[[MODEL_NAMES[["conditioned"]]]]$W
posf <- function(B, Z) rda_position(B, Z, NAX)
Pn_i <- posf(offset_coefficients(gea, "conditioned"), Zi)
for (S in names(SCEN)) {
  pr <- rast(SCEN[[S]]); cl <- pr[[CMAP]]; names(cl) <- names(CMAP)
  fut <- c(cl, present[[setdiff(names(USE), names(CMAP))]])[[names(USE)]]
  Zf <- scale(terra::extract(fut, ptsI)[, -1], center = ctr, scale = sdv)
  d <- max(abs(weighted_offset(Pn_i, posf(offset_coefficients(gea, "conditioned"), Zf),
                               W_COND) - chk[[paste0("offset_", S)]]))
  cat(sprintf("  %s reproduces genomic_offset_future_climate.R to %.3e\n", S, d))
  if (d > 1e-8) stop("genomic_offset_future_climate.R's offsets are not reproduced")
}

### localities and sites

loc <- meta$location_ID
Zl <- t(sapply(split(seq_len(nrow(Zi)), loc), function(i) colMeans(Zi[i, , drop = FALSE])))
colnames(Zl) <- colnames(Zi); LOCS <- rownames(Zl)
ptsS <- terra::project(vect(SITES, geom = c("lon", "lat"), crs = "EPSG:4326", keepgeom = TRUE),
                       crs(present))
env_s <- terra::extract(present, ptsS)[, -1]
if (any(is.na(env_s))) stop("a translocation site has no raster data")
Zs <- scale(env_s, center = ctr, scale = sdv); rownames(Zs) <- SITES$site

elev <- setNames(rep(NA_real_, length(LOCS)), LOCS)
ef <- file.path(REPO, "inputs", "locality_elevations.tsv")
if (file.exists(ef)) {
  e <- read.delim(ef, header = FALSE, stringsAsFactors = FALSE)
  m <- match(LOCS, e[[1]]); elev[!is.na(m)] <- e[[2]][m[!is.na(m)]]
}
county <- sapply(LOCS, function(l) if (mean(meta$lat[loc == l]) >= LAT_CUT) "Riverside" else "SanDiego")

### rda_site_positions.csv

prows <- list()
for (mn in names(MODELS)) {
  B <- MODELS[[mn]]$B; SW <- sqrt(MODELS[[mn]]$W)
  for (set in c("locality", "site")) {
    Z <- if (set == "locality") Zl else Zs
    P <- posf(B, Z)
    for (i in seq_len(nrow(P))) {
      r <- data.frame(site = rownames(Z)[i],
                      site_type = if (set == "locality") "sampled_locality" else "translocation_site",
                      model = mn, stringsAsFactors = FALSE)
      for (j in seq_len(NAX)) r[[paste0("RDA", j)]] <- P[i, j]
      for (j in seq_len(NAX)) r[[paste0("RDA", j, "_w")]] <- P[i, j] * SW[j]
      prows[[length(prows) + 1]] <- r
    }
  }
}
POS <- do.call(rbind, prows)
write.csv(POS, file.path(OUT, "rda_site_positions.csv"), row.names = FALSE)
cat(sprintf("\nrda_site_positions.csv: %d rows (%d sites x %d models)\n",
            nrow(POS), nrow(POS) / 2, length(MODELS)))

### locality_pair_offsets.csv

Pl <- lapply(MODELS, function(m) { P <- posf(m$B, Zl); rownames(P) <- LOCS; P })
pair_offset <- function(mn, a, b)
  weighted_offset(Pl[[mn]][a, ], Pl[[mn]][b, ], MODELS[[mn]]$W)
rows <- list()
for (i in seq_len(length(LOCS) - 1)) for (j in (i + 1):length(LOCS)) {
  a <- LOCS[i]; b <- LOCS[j]
  rows[[length(rows) + 1]] <- data.frame(
    loc1 = a, loc2 = b, county1 = county[[a]], county2 = county[[b]],
    pair_type = if (county[[a]] != county[[b]]) "between"
                else if (county[[a]] == "Riverside") "within_Riverside" else "within_SanDiego",
    elev1 = unname(elev[a]), elev2 = unname(elev[b]),
    offset_conditioned   = pair_offset(MODEL_NAMES[["conditioned"]],   a, b),
    offset_unconditioned = pair_offset(MODEL_NAMES[["unconditioned"]], a, b),
    env_distance = sqrt(sum((Zl[a, ] - Zl[b, ])^2)), stringsAsFactors = FALSE)
}
PAIRS <- do.call(rbind, rows)
write.csv(PAIRS, file.path(OUT, "locality_pair_offsets.csv"), row.names = FALSE)
cat(sprintf("locality_pair_offsets.csv: %d rows\n", nrow(PAIRS)))
cat("  pair types:", paste(sprintf("%s %d", names(table(PAIRS$pair_type)),
                                   as.integer(table(PAIRS$pair_type))), collapse = ", "), "\n")

### Check. Every translocation offset written by genomic_offset_translocations.R
### must be reproduced from the position table, in two ways: as the weighted
### distance between the two sites' raw coordinates, and as plain Euclidean
### distance between their scaled coordinates. Both sites of a pair are site
### rows, since that is how the offset is defined. A pair of sampled localities
### is checked the same way against locality_pair_offsets.csv, which confirms
### that the two files share one scale.

pub <- read.csv(file.path(OUT_DIR, "translocation_offset/translocation_offset.csv"),
                stringsAsFactors = FALSE)
pub <- pub[!is.na(pub$reference_pairs), ]       # the site-to-site pairs
if (!nrow(pub)) stop("the translocation table carries no site-to-site pair")
dist_from_positions <- function(a, b, mn, scaled) {
  cols <- paste0("RDA", seq_len(NAX), if (scaled) "_w" else "")
  x <- POS[POS$site == a & POS$model == mn, ]
  y <- POS[POS$site == b & POS$model == mn, ]
  if (!nrow(x) || !nrow(y)) stop("no position row for ", a, " or ", b, " under ", mn)
  d2 <- (unlist(x[cols]) - unlist(y[cols]))^2
  sqrt(sum(if (scaled) d2 else MODELS[[mn]]$W * d2))
}
cat("\nevery translocation pair, against the position table\n")
bad <- 0
for (i in seq_len(nrow(pub))) {
  mn <- pub$model[i]
  if (!mn %in% names(MODELS)) next
  raw <- dist_from_positions(pub$source_site[i], pub$recipient[i], mn, FALSE)
  scl <- dist_from_positions(pub$source_site[i], pub$recipient[i], mn, TRUE)
  ok <- abs(raw - pub$offset[i]) <= 1e-9 && abs(scl - pub$offset[i]) <= 1e-9
  if (!ok) bad <- bad + 1
  cat(sprintf("  %-32s %-18s as written %.6f | weighted %.6f | scaled %.6f %s\n",
              pub$pair[i], mn, pub$offset[i], raw, scl, if (ok) "" else "DIFFER"))
}

### A pair of sampled localities, to confirm one scale across the two files.
lp <- PAIRS[1, ]
for (mn in names(MODELS)) {
  fromfile <- lp[[if (mn == MODEL_NAMES[["conditioned"]]) "offset_conditioned"
                  else "offset_unconditioned"]]
  viapos <- dist_from_positions(lp$loc1, lp$loc2, mn, TRUE)
  cat(sprintf("  %s to %s, %-18s pair file %.6f | from positions %.6f %s\n",
              lp$loc1, lp$loc2, mn, fromfile, viapos,
              if (abs(fromfile - viapos) < 1e-9) "match" else "DIFFER"))
  if (abs(fromfile - viapos) > 1e-9) bad <- bad + 1
}
if (bad) stop(bad, " checks failed") else cat("\nall checks pass\n")

writeLines(c(
"# Locality pair offsets: the scaling", "",
"Written by `genomic_offset_locality_pairs.R`, from the canonical coefficients",
"of the saved fit, which is what the offset calculation itself uses. Nothing is",
"refitted.", "",
"## Positions", "",
"A site's position on constrained axis j is its standardized predictor vector",
"times the canonical coefficients. Predictors are standardized on the center and",
"scale of the 59 individuals, which is what the RDA was fitted on; localities are",
"the mean of their individuals, so localities with more individuals carry more",
"weight, exactly as in the fit.", "",
"## The weights are in the distance, not the coordinates", "",
"The offset is `sqrt(sum_j w_j (P1_j - P2_j)^2)`, weighted by each axis's share of",
"constrained variance. Distances measured off a plot of the raw coordinates would",
"therefore not equal the offsets. Both forms are given:", "",
"- `RDA1` to `RDA4`: positions as the model gives them. Use these to draw the ordination.",
"- `RDA1_w` to `RDA4_w`: each multiplied by `sqrt(w_j)`. Plain Euclidean distance on",
"  these is identically the offset, since",
"  `sum_j w_j (a_j - b_j)^2 = sum_j (sqrt(w_j) a_j - sqrt(w_j) b_j)^2`.", "",
sprintf("%d axes per model. Each model is weighted by its own share of", NAX),
"constrained variance, so the two differ:", "",
paste(sprintf("- `%s`: %s", names(MODELS),
              sapply(MODELS, function(m) paste(round(m$W, 6), collapse = ", "))),
      collapse = "\n"), "",
"## Translocation sites and sampled localities are separate rows", "",
"Rows whose `site_type` is `translocation_site` are the sites themselves. Rows",
"whose `site_type` is `sampled_locality` are the localities individuals came",
"from, named by their location identifier. A source site and the nearest",
"sampled locality are separate rows; the translocation offsets use the site rows.", "",
"## Caveat", "",
sprintf("The conditioned model explains %.2f%% of genetic variation (adjusted R2) and the unconditioned %.2f%%.",
        100 * gea$part_r2$adj.r.squared, 100 * gea$rda_r2$adj.r.squared),
"Genomic offset has not been validated against fitness."),
  file.path(OUT, "locality_pair_offset_README.md"))
cat("\nWrote", file.path(OUT, "rda_site_positions.csv"),
    ", locality_pair_offsets.csv, and locality_pair_offset_README.md\n")
