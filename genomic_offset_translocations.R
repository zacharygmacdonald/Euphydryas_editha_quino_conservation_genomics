# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# genomic_offset_translocations.R. Genomic offset for each documented
# translocation pair, every source and recipient read from the coordinates
# file, under the unconditioned and conditioned RDA models, with its percentile
# among all pairs of sampled localities, and the environmental and genomic
# (1 minus IBS) distance from each source to the sampled San Diego localities.
#
# Inputs:  $SITES_FILE (translocation sites: site, role, lat, lon, locality,
#          and optionally source_site; withheld); LAT_CUT (environment
#          variable, the latitude separating the two counties; withheld);
#          $OUT_DIR/GEA/quino_gea.rds
#          (from gea_rda_lfmm.R); $OUT_DIR/offset/offset_by_individual.csv and
#          offset_by_locality.csv (from genomic_offset_future_climate.R);
#          $OUT_DIR/landscape/quino_ibs.mdist and quino_ibs.mdist.id (1 minus
#          IBS, from genetic_distance_ibs.sh); $METADATA;
#          $CLIMATE_DIR/climatena_300m_reduced.tif and
#          $CLIMATE_DIR/ssp245_2071-2100.tif, ssp370_2071-2100.tif, and
#          ssp585_2071-2100.tif
# Outputs: $OUT_DIR/translocation_offset/translocation_environment.csv,
#          $OUT_DIR/translocation_offset/translocation_offset.csv, and
#          $OUT_DIR/translocation_offset/translocation_source_to_sandiego.csv
# Usage:   Rscript genomic_offset_translocations.R

### Nothing is refitted. The canonical coefficients, axis count, axis weights,
### and standardization come from the fit saved by gea_rda_lfmm.R, and each
### model is weighted by its own eigenvalues. The script stops unless it
### reproduces the climate offsets written by genomic_offset_future_climate.R.
### The climate offset measures the distance in the constrained ordination
### between a locality's position under present climate and under future
### climate. Here the recipient's present environment replaces future climate,
### so the quantity is how far a recipient's environment sits from the
### source's, in the units of the genotype-environment model: the offset
### between the source and recipient environments. It is symmetric in the two
### environments.
### Every translocation site is placed the same way, at the coordinate given
### for it, source and recipient alike, so that a pair is a distance between
### two sites and not between a site and a sampling point. The source
### populations were also sampled for genomic analysis, at localities near the
### coordinates given for them, and both extractions are written out so the
### two can be compared.
### Standardization is the RDA's own: the mean and standard deviation across
### the 59 individuals. That weights localities by sample size, which an
### unweighted locality mean would not, and restandardizing would move every
### position.
### Two models, as a sensitivity analysis. A pair may cross the latitude
### separating the two counties, which is the main axis of genomic structure,
### so the unconditioned model's offset for a crossing pair can reflect
### ancestry as well as environment. The model conditioned on the leading
### genotype principal components removes that axis. Both offsets are reported for every pair, and comparing them shows
### how sensitive each pair's offset is to that conditioning.
### Elevation is not extracted: it is not one of the seven RDA predictors, so
### it plays no part in the offset.

suppressPackageStartupMessages({library(terra)})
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
### genomic_offset_common.R holds the shared offset weighting, placement, and
### distance, and sits beside this script.
source(file.path(REPO, "genomic_offset_common.R"))
OUT <- file.path(OUT_DIR, "translocation_offset")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

PRESENT <- file.path(CLIMATE_DIR, "climatena_300m_reduced.tif")
SCEN <- c(ssp245 = file.path(CLIMATE_DIR, "ssp245_2071-2100.tif"),
          ssp370 = file.path(CLIMATE_DIR, "ssp370_2071-2100.tif"),
          ssp585 = file.path(CLIMATE_DIR, "ssp585_2071-2100.tif"))
USE <- c(continentality = "Normal_1991_2020_TD",
         temp_winter    = "Normal_1991_2020_Tave_wt",
         temp_summer    = "Normal_1991_2020_Tave_sm",
         precip_winter  = "Normal_1991_2020_PPT_wt",
         precip_summer  = "Normal_1991_2020_PPT_sm",
         EVI_median     = "EVI",
         heatload       = "heatload_unmasked")
CMAP <- c(continentality = "TD", temp_winter = "Tave_wt", temp_summer = "Tave_sm",
          precip_winter = "PPT_wt", precip_summer = "PPT_sm")

### the translocation sites, WGS84. The coordinates are withheld from the
### public repository because they locate an endangered species. Supply them
### as a CSV with columns site, role, lat, lon, and locality, and optionally
### source_site; columns are read by name.
SITES <- read.csv(SITES_FILE, stringsAsFactors = FALSE)
### The latitude separating Riverside County from San Diego County. It is
### withheld with the coordinates and supplied as the LAT_CUT environment
### variable.
LAT_CUT <- as.numeric(Sys.getenv("LAT_CUT", NA))
if (is.na(LAT_CUT)) stop("set LAT_CUT, the latitude separating the two counties")

### Every site-specific name comes out of the coordinates file, so no site or
### locality is named in this script. The file gives, per row: role, either
### source or recipient; source_site, naming which source supplied a recipient,
### which may be left empty when there is only one source; and locality, the
### identifier of the sampled locality a source population came from, used only
### for the side-by-side comparison and not for the offset.
stopifnot(all(c("site", "role", "lat", "lon") %in% names(SITES)))
if (anyDuplicated(SITES$site)) stop("the coordinates file repeats a site name")
SOURCE_SITES <- SITES$site[SITES$role == "source"]
RECIPIENTS   <- SITES$site[SITES$role == "recipient"]
if (!length(SOURCE_SITES) || !length(RECIPIENTS))
  stop("the coordinates file needs at least one source and one recipient")
if (is.null(SITES$locality)) stop("the coordinates file needs a locality column")
SOURCE_LOCALITY <- setNames(SITES$locality[match(SOURCE_SITES, SITES$site)], SOURCE_SITES)
if (any(is.na(SOURCE_LOCALITY) | SOURCE_LOCALITY == ""))
  stop("every source needs the locality it was sampled at")

### Which source supplied each recipient. With one source it is that source.
src_of <- if (!is.null(SITES$source_site)) {
  SITES$source_site[match(RECIPIENTS, SITES$site)]
} else {
  rep(NA_character_, length(RECIPIENTS))
}
src_of[is.na(src_of) | src_of == ""] <-
  if (length(SOURCE_SITES) == 1) SOURCE_SITES else NA_character_
if (any(is.na(src_of)))
  stop("with more than one source, every recipient needs a source_site")
if (!all(src_of %in% SOURCE_SITES)) stop("a recipient names a source that is not in the file")
PAIRS <- data.frame(source_site = src_of,
                    source_locality = unname(SOURCE_LOCALITY[src_of]),
                    recipient = RECIPIENTS, stringsAsFactors = FALSE)

### Which side of the latitude separating the two counties each site falls
### on (north, Riverside; south, San Diego), so a pair that crosses the county
### division is identified from the coordinates rather than named in advance.
site_county <- setNames(ifelse(SITES$lat >= LAT_CUT, "north", "south"), SITES$site)

### the fit, and genomic_offset_future_climate.R's standardization

gea <- readRDS(file.path(OUT_DIR, "GEA/quino_gea.rds"))
present <- rast(PRESENT)[[USE]]; names(present) <- names(USE)
build_future <- function(f) {
  pr <- rast(f); cl <- pr[[CMAP]]; names(cl) <- names(CMAP)
  c(cl, present[[setdiff(names(USE), names(CMAP))]])[[names(USE)]]
}
meta <- read.csv(METADATA, stringsAsFactors = FALSE)
meta$sample <- trimws(meta$sample); meta <- meta[match(gea$samples, meta$sample), ]
stopifnot(identical(meta$sample, gea$samples))
ptsI <- terra::project(vect(meta, geom = c("lon", "lat"), crs = "EPSG:4326", keepgeom = TRUE),
                       crs(present))
env_ind <- terra::extract(present, ptsI)[, -1]
ctr <- colMeans(env_ind); sdv <- apply(env_ind, 2, sd)
Zi <- scale(env_ind, center = ctr, scale = sdv)

naxes <- offset_axis_count(gea)
MODELS <- list(
  unconditioned     = list(B = offset_coefficients(gea, "unconditioned"),
                           W = offset_axis_weights(gea, "unconditioned", naxes)),
  conditioned_PC1_3 = list(B = offset_coefficients(gea, "conditioned"),
                           W = offset_axis_weights(gea, "conditioned",   naxes)))
posf <- function(B, Z) rda_position(B, Z, naxes)
### distance from every row of A to the single position b
wd <- function(A, b, W) weighted_offset(matrix(b, nrow(A), length(b), byrow = TRUE), A, W)
cat(sprintf("axes %d\nconditioned adj R2 %.5f, unconditioned %.5f\n",
            naxes, gea$part_r2$adj.r.squared, gea$rda_r2$adj.r.squared))
for (mn in names(MODELS))
  cat(sprintf("  %-18s weights %s\n", mn, paste(round(MODELS[[mn]]$W, 4), collapse = ", ")))
W_COND <- MODELS$conditioned_PC1_3$W

### the offsets written by genomic_offset_future_climate.R must be reproduced
chk <- read.csv(file.path(OUT_DIR, "offset/offset_by_individual.csv"), stringsAsFactors = FALSE)
chk <- chk[match(gea$samples, chk$sample), ]
P_now_i <- posf(offset_coefficients(gea, "conditioned"), Zi)
for (S in names(SCEN)) {
  Zf <- scale(terra::extract(build_future(SCEN[[S]]), ptsI)[, -1], center = ctr, scale = sdv)
  mine <- weighted_offset(P_now_i, posf(offset_coefficients(gea, "conditioned"), Zf), W_COND)
  d <- max(abs(mine - chk[[paste0("offset_", S)]]))
  cat(sprintf("  %s reproduces the climate offsets to %.3e\n", S, d))
  if (d > 1e-8) stop("the climate offsets of genomic_offset_future_climate.R are not reproduced")
}

### environments at the translocation sites and the sampled localities

ptsS <- terra::project(vect(SITES, geom = c("lon", "lat"), crs = "EPSG:4326", keepgeom = TRUE),
                       crs(present))
env_s <- terra::extract(present, ptsS)[, -1]
if (any(is.na(env_s))) stop("a translocation site has no raster data")
Zs <- scale(env_s, center = ctr, scale = sdv)
rownames(Zs) <- SITES$site

### locality environments, as the mean over that locality's individuals
loc <- meta$location_ID
Zl <- t(sapply(split(seq_len(nrow(Zi)), loc), function(i) colMeans(Zi[i, , drop = FALSE])))
colnames(Zl) <- colnames(Zi)
LOCS <- rownames(Zl)

### written out: raw and standardized, for every site and for the localities
### the sources were sampled at, so the two placements can be compared
envout <- rbind(
  data.frame(site = SITES$site, role = SITES$role, lat = SITES$lat, lon = SITES$lon,
             locality = NA_character_, env_s, stringsAsFactors = FALSE),
  data.frame(site = SOURCE_SITES, role = "source, at its sampled locality",
             lat = meta$lat[match(SOURCE_LOCALITY, loc)],
             lon = meta$lon[match(SOURCE_LOCALITY, loc)],
             locality = unname(SOURCE_LOCALITY),
             env_ind[match(SOURCE_LOCALITY, loc), ], stringsAsFactors = FALSE))
names(envout)[6:12] <- names(USE)
zs <- rbind(Zs, Zl[SOURCE_LOCALITY, , drop = FALSE])
colnames(zs) <- paste0("z_", names(USE))
envout <- cbind(envout, zs)
write.csv(envout, file.path(OUT, "translocation_environment.csv"), row.names = FALSE)

### offsets

eudist <- function(a, b) sqrt(sum((a - b)^2))
rows <- list()
for (mn in names(MODELS)) {
  B <- MODELS[[mn]]$B; W <- MODELS[[mn]]$W
  Pl <- posf(B, Zl); rownames(Pl) <- LOCS
  Ps <- posf(B, Zs); rownames(Ps) <- SITES$site

  ### the reference distribution: every distinct pair of sampled localities.
  ### The offset is symmetric, so ordered pairs would duplicate these.
  ref <- c()
  for (i in seq_len(length(LOCS) - 1)) for (j in (i + 1):length(LOCS))
    ref <- c(ref, wd(matrix(Pl[i, ], 1), Pl[j, ], W))

  ### Both sites of a pair are placed at their own coordinates.
  for (k in seq_len(nrow(PAIRS))) {
    ss <- PAIRS$source_site[k]; sl <- PAIRS$source_locality[k]; rc <- PAIRS$recipient[k]
    off <- wd(matrix(Ps[ss, ], 1), Ps[rc, ], W)
    rows[[length(rows) + 1]] <- data.frame(
      pair = sprintf("%s to %s", ss, rc),
      source_site = ss, source_locality = sl, source_coordinate = "site",
      recipient = rc,
      crosses_county_line = site_county[[ss]] != site_county[[rc]],
      model = mn, offset = off,
      percentile_in_locality_pairs = 100 * mean(ref <= off),
      reference_pairs = length(ref),
      env_distance_standardized = eudist(Zs[ss, ], Zs[rc, ]),
      stringsAsFactors = FALSE)
  }
  cat(sprintf("\n%s:\n", mn))
  cat(sprintf("  reference: %d locality pairs, offset %.4f to %.4f\n",
              length(ref), min(ref), max(ref)))
  for (r in rows[sapply(rows, function(x) x$model == mn)])
    cat(sprintf("  %-32s offset %.4f  %5.1fth pct  env dist %.3f%s\n",
                r$pair, r$offset, r$percentile_in_locality_pairs,
                r$env_distance_standardized,
                if (r$crosses_county_line) "   crosses the county line" else ""))
}
OFF <- do.call(rbind, rows)

### the climate-change offsets of the source localities, from
### genomic_offset_future_climate.R
cl <- read.csv(file.path(OUT_DIR, "offset/offset_by_locality.csv"), stringsAsFactors = FALSE)
cl <- cl[cl$location_ID %in% SOURCE_LOCALITY, ]
cat("\nclimate-change offsets of the source localities:\n")
for (i in seq_len(nrow(cl)))
  cat(sprintf("  %-4s ssp245 %.4f  ssp370 %.4f  ssp585 %.4f\n", cl$location_ID[i],
              cl$offset_ssp245[i], cl$offset_ssp370[i], cl$offset_ssp585[i]))
for (i in seq_len(nrow(cl))) for (S in names(SCEN))
  OFF <- rbind(OFF, data.frame(
    pair = sprintf("%s under %s", cl$location_ID[i], S),
    source_site = names(SOURCE_LOCALITY)[match(cl$location_ID[i], SOURCE_LOCALITY)],
    source_locality = cl$location_ID[i], source_coordinate = "sampled locality",
    recipient = paste("future climate,", S),
    crosses_county_line = NA, model = "conditioned_PC1_3, climate change",
    offset = cl[[paste0("offset_", S)]][i],
    percentile_in_locality_pairs = NA, reference_pairs = NA,
    env_distance_standardized = NA, stringsAsFactors = FALSE))
write.csv(OFF, file.path(OUT, "translocation_offset.csv"), row.names = FALSE)

### environmental and genetic distance from each source to the sampled
### San Diego localities

sd_loc <- sort(unique(loc[meta$lat < LAT_CUT]))
### the 1 - IBS matrix as PLINK wrote it, which is the same matrix
### figure_data_tables.R reformats, read here from its own source so that this
### script does not depend on figure_data_tables.R
G <- as.matrix(read.table(file.path(OUT_DIR, "landscape/quino_ibs.mdist")))
dimnames(G) <- list(read.table(file.path(OUT_DIR, "landscape/quino_ibs.mdist.id"))[, 2],
                    read.table(file.path(OUT_DIR, "landscape/quino_ibs.mdist.id"))[, 2])
gl <- function(a, b) {
  ia <- gea$samples[loc == a]; ib <- gea$samples[loc == b]
  mean(G[ia, ib])
}
drows <- list()
for (s in SOURCE_LOCALITY) for (tl in sd_loc) {
  if (tl == s) next
  drows[[length(drows) + 1]] <- data.frame(
    source_locality = s,
    source_site = names(SOURCE_LOCALITY)[match(s, SOURCE_LOCALITY)],
    target_locality = tl, env_distance_standardized = eudist(Zl[s, ], Zl[tl, ]),
    genetic_distance_1minus_ibs = gl(s, tl), stringsAsFactors = FALSE)
}
D <- do.call(rbind, drows)
write.csv(D, file.path(OUT, "translocation_source_to_sandiego.csv"), row.names = FALSE)
cat(sprintf("\nsource to the %d sampled San Diego localities:\n", length(sd_loc)))
for (s in SOURCE_LOCALITY) {
  g <- D[D$source_locality == s, ]
  cat(sprintf("  %-4s env distance %.3f to %.3f (mean %.3f), 1-IBS %.4f to %.4f (mean %.4f)\n",
              s, min(g$env_distance_standardized), max(g$env_distance_standardized),
              mean(g$env_distance_standardized), min(g$genetic_distance_1minus_ibs),
              max(g$genetic_distance_1minus_ibs), mean(g$genetic_distance_1minus_ibs)))
}
cat("\nWrote", file.path(OUT, "translocation_environment.csv"),
    ", translocation_offset.csv, and translocation_source_to_sandiego.csv\n")
