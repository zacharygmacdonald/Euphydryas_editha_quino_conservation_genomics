# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# assisted_migration_source_combinations.R. Source localities, singly and in
# combinations of two and three, for the projected climate refuge, ranked by
# genomic offset between each source's present environment and the refuge
# patch's future climate under three scenarios and both RDA models, with the
# stability of those rankings.
#
# Inputs:  $REFUGIA_TIF (projected refuge raster); $OUT_DIR/GEA/quino_gea.rds
#          (from gea_rda_lfmm.R); $OUT_DIR/offset/offset_by_individual.csv
#          (from genomic_offset_future_climate.R); $METADATA;
#          $CLIMATE_DIR/climatena_300m_reduced.tif and
#          $CLIMATE_DIR/ssp245_2071-2100.tif, ssp370_2071-2100.tif, and
#          ssp585_2071-2100.tif
# Outputs: $OUT_DIR/source_matching/source_patch_summary.tsv,
#          source_patch_environment.csv, source_locality_rankings.csv,
#          source_ranking_robustness.csv, and source_combinations.csv
# Usage:   Rscript assisted_migration_source_combinations.R

### Nothing is refitted. The canonical coefficients and each model's own axis
### weights come from the fit saved by gea_rda_lfmm.R. The script stops unless
### it reproduces the climate offsets written by genomic_offset_future_climate.R.
###
### The patch is one environment per scenario: the mean of each of the seven
### predictors across the patch cells, assembled as build_future() does, with
### the five climate variables from that scenario and EVI_median and heatload
### from the present-day raster. That matches how Table S10 treats a recipient
### site, as a single point.
###
### Only the five climate variables differ. EVI_median and heatload are not
### projected: build_future() carries both forward from the present day.
### Including them would add a displacement that is identical under all three
### scenarios and, where the patch lies outside the range spanned by the
### sampled localities, rests on extrapolating the model beyond the environment
### it was fitted on. The patch's EVI_median and heatload are therefore set
### equal to each source locality's own present values, so those two
### contribute nothing and the comparison is on climate alone. The patch values
### and the sampled range are written to source_patch_environment.csv. A
### comparison between two present-day sites is different: there the two held
### predictors differ between source and recipient, so such a comparison keeps
### all seven.
###
### A combination is the average position of its member localities. Because
### the projection from environment to ordination is linear, that is the same
### as the position of the average environment, so combinations are handled by
### averaging the standardized predictors. The TOPN_MIX best combinations of
### each size are saved, so the permutation null always finds both sizes.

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
### The projected refuge raster, supplied in $DATA_DIR.
REFUGIA_TIF <- Sys.getenv("REFUGIA_TIF", file.path(DATA_DIR, "refugia_TSS_futures_mess0.tif"))
source(file.path(REPO, "genomic_offset_common.R"))
OUT <- file.path(OUT_DIR, "source_matching")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

PRESENT <- file.path(CLIMATE_DIR, "climatena_300m_reduced.tif")
SCEN <- c(ssp245 = file.path(CLIMATE_DIR, "ssp245_2071-2100.tif"),
          ssp370 = file.path(CLIMATE_DIR, "ssp370_2071-2100.tif"),
          ssp585 = file.path(CLIMATE_DIR, "ssp585_2071-2100.tif"))
REFUGIA <- REFUGIA_TIF
USE <- c(continentality = "Normal_1991_2020_TD", temp_winter = "Normal_1991_2020_Tave_wt",
         temp_summer = "Normal_1991_2020_Tave_sm", precip_winter = "Normal_1991_2020_PPT_wt",
         precip_summer = "Normal_1991_2020_PPT_sm", EVI_median = "EVI",
         heatload = "heatload_unmasked")
CMAP <- c(continentality = "TD", temp_winter = "Tave_wt", temp_summer = "Tave_sm",
          precip_winter = "PPT_wt", precip_summer = "PPT_sm")
HELD <- c("EVI_median", "heatload")      # carried from the present, not projected
NAX <- 4; MINCELL <- 3; TOPN <- 3
TOPN_MIX <- 10                  # best combinations saved per size
VERSIONS <- "climate_only"      # held predictors set to the source's own values

### the fits, and genomic_offset_future_climate.R's standardization

gea <- readRDS(file.path(OUT_DIR, "GEA/quino_gea.rds"))
stopifnot(offset_axis_count(gea) == NAX)
MODELS <- list(
  conditioned_PC1_3 = list(B = offset_coefficients(gea, "conditioned"),
                           W = offset_axis_weights(gea, "conditioned",   NAX)),
  unconditioned     = list(B = offset_coefficients(gea, "unconditioned"),
                           W = offset_axis_weights(gea, "unconditioned", NAX)))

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
loc <- meta$location_ID
Zl <- t(sapply(split(seq_len(nrow(Zi)), loc), function(i) colMeans(Zi[i, , drop = FALSE])))
colnames(Zl) <- names(USE); LOCS <- rownames(Zl)

posf <- function(B, Z) rda_position(B, Z, NAX)
wd <- function(a, b, W) weighted_offset(a, b, W)

### the offsets written by genomic_offset_future_climate.R must be reproduced
chk <- read.csv(file.path(OUT_DIR, "offset/offset_by_individual.csv"),
                stringsAsFactors = FALSE)
chk <- chk[match(gea$samples, chk$sample), ]
for (S in names(SCEN)) {
  Zf <- scale(terra::extract(build_future(SCEN[[S]]), ptsI)[, -1], center = ctr, scale = sdv)
  for (mn in names(MODELS)) {
    B <- MODELS[[mn]]$B; W <- MODELS[[mn]]$W
    mine <- sqrt(as.numeric(((posf(B, Zf) - posf(B, Zi))^2) %*% W))
    col <- if (mn == "conditioned_PC1_3") paste0("offset_", S) else paste0("offset_", S, "_uncond")
    d <- max(abs(mine - chk[[col]]))
    if (d > 1e-8) stop("the climate offsets are not reproduced for ",
                       mn, " ", S, ": ", d)
  }
}
cat("the climate offsets are reproduced for both models and all three scenarios\n")

### 1. the patch

r <- rast(REFUGIA)
b <- classify(r, cbind(0, NA)); b[b != 1] <- NA
pt <- patches(b, directions = 8, zeroAsNA = TRUE)
fr <- freq(pt); fr <- fr[fr$count >= MINCELL, ]
big <- fr$value[which.max(fr$count)]
keep <- pt; keep[keep != big] <- NA
xy <- as.data.frame(keep, xy = TRUE, na.rm = TRUE)
cenxy <- vect(data.frame(x = mean(xy$x), y = mean(xy$y)), geom = c("x", "y"), crs = crs(r))
cc <- crds(terra::project(cenxy, "EPSG:4326"))
cat(sprintf("\npatch: %d cells, %.1f km2, centroid %.5f %.5f (lon, lat); %d patches passed the %d-cell filter\n",
            nrow(xy), nrow(xy) * prod(res(r)) / 1e6, cc[1], cc[2], nrow(fr), MINCELL))
pv <- terra::project(vect(xy[, c("x", "y")], geom = c("x", "y"), crs = crs(r)), crs(present))
writeLines(c(sprintf("cells\t%d", nrow(xy)),
             sprintf("area_km2\t%.2f", nrow(xy) * prod(res(r)) / 1e6),
             sprintf("centroid_lon\t%.6f", cc[1]), sprintf("centroid_lat\t%.6f", cc[2]),
             sprintf("patches_ge_%d_cells\t%d", MINCELL, nrow(fr)),
             sprintf("connectivity\t8-neighbor"),
             sprintf("min_patch_cells\t%d", MINCELL)),
           file.path(OUT, "source_patch_summary.tsv"))

### 2. the patch environment, one point per scenario

Zp <- list(); envrows <- list()
for (S in names(SCEN)) {
  fe <- terra::extract(build_future(SCEN[[S]]), pv)[, -1]
  Zc <- scale(fe, center = ctr, scale = sdv)
  Zp[[S]] <- colMeans(Zc, na.rm = TRUE)
  for (v in names(USE)) {
    lr <- range(Zl[, v])
    envrows[[length(envrows) + 1]] <- data.frame(
      scenario = S, predictor = v, held_at_present = v %in% HELD,
      patch_mean_raw = mean(fe[[v]], na.rm = TRUE),
      patch_median_raw = median(fe[[v]], na.rm = TRUE),
      patch_min_raw = min(fe[[v]], na.rm = TRUE), patch_max_raw = max(fe[[v]], na.rm = TRUE),
      patch_mean_z = Zp[[S]][v], patch_median_z = median(Zc[, v], na.rm = TRUE),
      patch_min_z = min(Zc[, v], na.rm = TRUE), patch_max_z = max(Zc[, v], na.rm = TRUE),
      locality_min_z = lr[1], locality_max_z = lr[2],
      patch_mean_outside_locality_range = Zp[[S]][v] < lr[1] || Zp[[S]][v] > lr[2],
      stringsAsFactors = FALSE)
  }
}
ENV <- do.call(rbind, envrows)
write.csv(ENV, file.path(OUT, "source_patch_environment.csv"), row.names = FALSE)
cat("\npatch mean predictors, standardized, against the locality range:\n")
e1 <- ENV[ENV$scenario == "ssp245", ]
for (i in seq_len(nrow(e1))) {
  g <- ENV[ENV$predictor == e1$predictor[i], ]
  cat(sprintf("  %-14s %s patch mean %s  locality [%6.2f,%6.2f]%s\n",
              e1$predictor[i], if (e1$held_at_present[i]) "(held)" else "      ",
              paste(sprintf("%+6.2f", g$patch_mean_z), collapse = " "),
              e1$locality_min_z[i], e1$locality_max_z[i],
              if (any(g$patch_mean_outside_locality_range)) "   OUTSIDE" else ""))
}

### 3. source offsets, both models, all scenarios

### target(source, scenario, version): the patch environment a given source is
### compared against, with the two held predictors set to the source's own
### values so they cancel.
target <- function(zsrc, S, version) {
  z <- Zp[[S]]
  if (version == "climate_only") z[HELD] <- zsrc[HELD]
  z
}
rank_rows <- list(); rankmat <- list()
for (S in names(SCEN)) for (mn in names(MODELS)) for (ver in VERSIONS) {
  B <- MODELS[[mn]]$B; W <- MODELS[[mn]]$W
  off <- sapply(LOCS, function(l)
    wd(posf(B, rbind(Zl[l, ]))[1, ], posf(B, rbind(target(Zl[l, ], S, ver)))[1, ], W))
  ed <- sapply(LOCS, function(l) sqrt(sum((Zl[l, ] - target(Zl[l, ], S, ver))^2)))
  key <- paste(S, mn, ver, sep = "|")
  rankmat[[key]] <- off
  rank_rows[[length(rank_rows) + 1]] <- data.frame(
    scenario = S, model = mn, version = ver, locality = LOCS,
    offset = as.numeric(off), offset_rank = rank(off, ties.method = "min"),
    env_distance = as.numeric(ed), env_distance_rank = rank(ed, ties.method = "min"),
    stringsAsFactors = FALSE)
}
RANK <- do.call(rbind, rank_rows)
write.csv(RANK, file.path(OUT, "source_locality_rankings.csv"), row.names = FALSE)

top <- function(S, mn, ver, n = TOPN) names(sort(rankmat[[paste(S, mn, ver, sep = "|")]]))[seq_len(n)]
cat(sprintf("\ntop %d source localities\n", TOPN))
for (ver in VERSIONS) { cat(sprintf("-- %s\n", ver))
  for (mn in names(MODELS)) for (S in names(SCEN))
    cat(sprintf("   %-18s %-7s %s\n", mn, S, paste(top(S, mn, ver), collapse = ", "))) }

### 4. how stable the rankings are

sp <- function(a, b) cor(a, b, method = "spearman")
rb <- list()
add <- function(what, comparison, ver, mn, rho)
  rb[[length(rb) + 1]] <<- data.frame(test = what, comparison = comparison,
    version = ver, model = mn, spearman_rho = rho, stringsAsFactors = FALSE)

### between scenarios
for (ver in VERSIONS) for (mn in names(MODELS)) {
  sc <- names(SCEN)
  for (i in 1:(length(sc) - 1)) for (j in (i + 1):length(sc))
    add("4a scenario pair", paste(sc[i], "vs", sc[j]), ver, mn,
        sp(rankmat[[paste(sc[i], mn, ver, sep = "|")]], rankmat[[paste(sc[j], mn, ver, sep = "|")]]))
}
### conditioned against unconditioned
for (ver in VERSIONS) for (S in names(SCEN))
  add("4b model pair", paste("conditioned vs unconditioned,", S), ver, "both",
      sp(rankmat[[paste(S, "conditioned_PC1_3", ver, sep = "|")]],
         rankmat[[paste(S, "unconditioned", ver, sep = "|")]]))
### offset against plain environmental distance
for (ver in VERSIONS) for (mn in names(MODELS)) for (S in names(SCEN)) {
  g <- RANK[RANK$scenario == S & RANK$model == mn & RANK$version == ver, ]
  add("4c offset vs env distance", S, ver, mn, sp(g$offset, g$env_distance))
}
RB <- do.call(rbind, rb)
write.csv(RB, file.path(OUT, "source_ranking_robustness.csv"), row.names = FALSE)
cat("\nranking robustness\n")
for (i in seq_len(nrow(RB)))
  cat(sprintf("  %-26s %-38s %-13s %-18s %+0.3f\n", RB$test[i], RB$comparison[i],
              RB$version[i], RB$model[i], RB$spearman_rho[i]))

### 5. combinations of two and three sources

mixrows <- list()
for (S in names(SCEN)) for (mn in names(MODELS)) for (ver in VERSIONS) {
  B <- MODELS[[mn]]$B; W <- MODELS[[mn]]$W
  best1 <- min(rankmat[[paste(S, mn, ver, sep = "|")]])
  cand <- list()
  for (k in 2:3) {
    cmb <- combn(LOCS, k, simplify = FALSE)
    for (cm in cmb) {
      z <- colMeans(Zl[cm, , drop = FALSE])
      o <- wd(posf(B, rbind(z))[1, ], posf(B, rbind(target(z, S, ver)))[1, ], W)
      cand[[length(cand) + 1]] <- list(k = k, m = cm, o = o)
    }
  }
  os <- sapply(cand, function(x) x$o); ks <- sapply(cand, function(x) x$k)
  ### the best TOPN_MIX of each size, so both sizes are always present
  sel <- unlist(lapply(2:3, function(k) { i <- which(ks == k); i[order(os[i])][seq_len(min(TOPN_MIX, length(i)))] }))
  for (i in sel) {
    x <- cand[[i]]
    mixrows[[length(mixrows) + 1]] <- data.frame(
      scenario = S, model = mn, version = ver, n_localities = x$k,
      localities = paste(x$m, collapse = "+"), offset = x$o,
      best_single_offset = best1, improvement = best1 - x$o,
      improvement_pct = 100 * (best1 - x$o) / best1, stringsAsFactors = FALSE)
  }
}
MIX <- do.call(rbind, mixrows)
MIX <- MIX[order(MIX$scenario, MIX$model, MIX$version, MIX$offset), ]
for (S in names(SCEN)) for (mn in names(MODELS)) for (k in 2:3)
  if (!any(MIX$scenario == S & MIX$model == mn & MIX$n_localities == k))
    stop("no size-", k, " combination saved for ", mn, " ", S)
write.csv(MIX, file.path(OUT, "source_combinations.csv"), row.names = FALSE)
cat("\nbest combinations, conditioned model\n")
for (ver in VERSIONS) for (S in names(SCEN)) {
  g <- MIX[MIX$model == "conditioned_PC1_3" & MIX$version == ver & MIX$scenario == S, ][1:3, ]
  cat(sprintf("  %-13s %-7s %s\n", ver, S,
      paste(sprintf("%s %.4f (%+.1f%%)", g$localities, g$offset, -g$improvement_pct),
            collapse = "   ")))
}

cat("\nWrote", OUT, "\n")
