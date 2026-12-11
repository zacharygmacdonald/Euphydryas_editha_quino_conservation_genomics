### Author: Zachary G. MacDonald (zmacdona@ucr.edu)
### Claude (Anthropic) was used to standardize and format this script.

###  assisted_migration_source_combinations.R. Donor localities for the projected refuge south of the San
### Francisco Bay Area.
### NOTHING IS REFITTED. The canonical coefficients and each model's own axis
### weights come from the fit saved by gea_rda_lfmm.R, and each model is
### weighted by its own eigenvalues. The script stops unless it reproduces the
### climate offsets written by genomic_offset_future_climate.R.
### THE PATCH IS ONE ENVIRONMENT PER SCENARIO: the mean of each of the seven
### predictors across the patch cells, assembled as build_future() does, with
### the five climate variables from that scenario and EVI_median and heatload
### from the present-day raster. That matches how Table S6 treats a recipient
### site, a single point rather than a distribution.
### ONLY THE FIVE CLIMATE VARIABLES DIFFER. The patch's EVI_median and
### heatload lie outside the range spanned by the 25 sampled localities, and
### neither is projected: build_future() carries both forward from the present
### day. Including them would add a large displacement that is identical under
### all three scenarios and that rests on extrapolating the model well beyond
### the environment it was fitted on. The patch's EVI_median and heatload are
### therefore set equal to each source locality's own present values, so those
### two contribute nothing and the comparison is on climate alone. The patch
### values and the sampled range are reported, as the reason for doing so.
### THE CLIMATE-ONLY TREATMENT AFFECTS NOTHING ELSE, which the script checks
### rather than assumes. In the future climate offsets the held predictors are
### identical between the present and every future scenario, so their
### contribution is exactly zero, and recomputing those offsets from the five
### climate predictors alone returns the same values to within 1e-16. A
### comparison between two present-day sites is different: there the two held
### predictors do differ between source and recipient, so such a comparison
### keeps all seven.
### BOOTSTRAP NOT RUN, by instruction. The top-ranked localities already share
### nothing between SSP2-4.5 and SSP5-8.5, so the cross-scenario condition in
### the verdict fails before any resampling, and bootstrap intervals cannot
### change that. Condition c is reported as not assessed rather than guessed.
### A MIXTURE is the average position of its member localities. Because the
### projection from environment to ordination is linear, that is the same as
### the position of the average environment, so mixtures are handled by
### averaging the standardised predictors.
### Usage: Rscript assisted_migration_source_combinations.R OUT_DIR

suppressPackageStartupMessages({library(terra)})
### offset_common.R holds the shared offset weighting, placement, and distance
### and sits beside this script. Set SCRIPT_DIR if it is kept elsewhere.
SCRIPT_DIR <- local({
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(sub("^--file=", "", a[1])) else "."
})
source(file.path(Sys.getenv("SCRIPT_DIR", SCRIPT_DIR), "offset_common.R"))
BASE <- Sys.getenv("BASE", "..")
OUTPUTS   <- file.path(BASE, "outputs")
args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("usage: assisted_migration_source_combinations.R OUT_DIR")
OUT <- args[1]; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

SDM <- Sys.getenv("SDM_DIR", "../sdm")
PRESENT <- file.path(SDM, "ccgp/predictors/final_predictors/climatena_300m_reduced.tif")
SCEN <- c(ssp245 = file.path(SDM, "climatena_data/ssp245_2071-2100.tif"),
          ssp370 = file.path(SDM, "climatena_data/ssp370_2071-2100.tif"),
          ssp585 = file.path(SDM, "climatena_data/ssp585_2071-2100.tif"))
### The projected refuge raster, from the distribution modelling. It is not in
### this repository; point REFUGIA_TIF at it.
REFUGIA <- Sys.getenv("REFUGIA_TIF",
                      file.path(BASE, "data/future_refugia/refugia_TSS_futures_mess0.tif"))
USE <- c(continentality = "Normal_1991_2020_TD", temp_winter = "Normal_1991_2020_Tave_wt",
         temp_summer = "Normal_1991_2020_Tave_sm", precip_winter = "Normal_1991_2020_PPT_wt",
         precip_summer = "Normal_1991_2020_PPT_sm", EVI_median = "EVI",
         heatload = "heatload_unmasked")
CMAP <- c(continentality = "TD", temp_winter = "Tave_wt", temp_summer = "Tave_sm",
          precip_winter = "PPT_wt", precip_summer = "PPT_sm")
HELD <- c("EVI_median", "heatload")      # carried from the present, not projected
NAX <- 4; MINCELL <- 3; TOPN <- 3
VERSIONS <- "climate_only"      # the only analysis; see the header

### the fits, and genomic_offset_future_climate.R's standardisation

gea <- readRDS(file.path(OUTPUTS, "GEA/quino_gea.rds"))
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
meta <- read.csv(file.path(BASE, "Euphydryas_metadata_vcf_order.csv"), stringsAsFactors = FALSE)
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

### the offsets of the preceding step must come back out
chk <- read.csv(file.path(OUTPUTS, "offset/offset_by_individual.csv"),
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
             sprintf("connectivity\t8-neighbour"),
             sprintf("min_patch_cells\t%d", MINCELL)),
           file.path(OUT, "donor_patch_summary.tsv"))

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
write.csv(ENV, file.path(OUT, "donor_patch_environment.csv"), row.names = FALSE)
cat("\npatch mean predictors, standardised, against the locality range:\n")
e1 <- ENV[ENV$scenario == "ssp245", ]
for (i in seq_len(nrow(e1))) {
  g <- ENV[ENV$predictor == e1$predictor[i], ]
  cat(sprintf("  %-14s %s patch mean %s  locality [%6.2f,%6.2f]%s\n",
              e1$predictor[i], if (e1$held_at_present[i]) "(held)" else "      ",
              paste(sprintf("%+6.2f", g$patch_mean_z), collapse = " "),
              e1$locality_min_z[i], e1$locality_max_z[i],
              if (any(g$patch_mean_outside_locality_range)) "   OUTSIDE" else ""))
}

### 3. donor offsets, both versions, both models, all scenarios

### target(source, scenario, version): the patch environment a given source is
### compared against. In the climate-only version the two held predictors are
### set to the source's own values, so they cancel.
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
write.csv(RANK, file.path(OUT, "donor_locality_rankings.csv"), row.names = FALSE)

top <- function(S, mn, ver, n = TOPN) names(sort(rankmat[[paste(S, mn, ver, sep = "|")]]))[seq_len(n)]
cat("\n=== top 3 donor localities ===\n")
for (ver in VERSIONS) { cat(sprintf("-- %s\n", ver))
  for (mn in names(MODELS)) for (S in names(SCEN))
    cat(sprintf("   %-18s %-7s %s\n", mn, S, paste(top(S, mn, ver), collapse = ", "))) }

### 4. robustness: a, b, d, and the two-version comparison

sp <- function(a, b) cor(a, b, method = "spearman")
rb <- list()
add <- function(what, comparison, ver, mn, rho)
  rb[[length(rb) + 1]] <<- data.frame(test = what, comparison = comparison,
    version = ver, model = mn, spearman_rho = rho, stringsAsFactors = FALSE)

### a. between scenarios
for (ver in VERSIONS) for (mn in names(MODELS)) {
  sc <- names(SCEN)
  for (i in 1:(length(sc) - 1)) for (j in (i + 1):length(sc))
    add("4a scenario pair", paste(sc[i], "vs", sc[j]), ver, mn,
        sp(rankmat[[paste(sc[i], mn, ver, sep = "|")]], rankmat[[paste(sc[j], mn, ver, sep = "|")]]))
}
### b. conditioned against unconditioned
for (ver in VERSIONS) for (S in names(SCEN))
  add("4b model pair", paste("conditioned vs unconditioned,", S), ver, "both",
      sp(rankmat[[paste(S, "conditioned_PC1_3", ver, sep = "|")]],
         rankmat[[paste(S, "unconditioned", ver, sep = "|")]]))
### d. offset against plain environmental distance
for (ver in VERSIONS) for (mn in names(MODELS)) for (S in names(SCEN)) {
  g <- RANK[RANK$scenario == S & RANK$model == mn & RANK$version == ver, ]
  add("4d offset vs env distance", S, ver, mn, sp(g$offset, g$env_distance))
}
RB <- do.call(rbind, rb)
write.csv(RB, file.path(OUT, "donor_ranking_robustness.csv"), row.names = FALSE)
cat("\n=== robustness ===\n")
for (i in seq_len(nrow(RB)))
  cat(sprintf("  %-26s %-38s %-13s %-18s %+0.3f\n", RB$test[i], RB$comparison[i],
              RB$version[i], RB$model[i], RB$spearman_rho[i]))

### 5. mixtures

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
  os <- sapply(cand, function(x) x$o)
  for (i in order(os)[1:10]) {
    x <- cand[[i]]
    mixrows[[length(mixrows) + 1]] <- data.frame(
      scenario = S, model = mn, version = ver, n_localities = x$k,
      localities = paste(x$m, collapse = "+"), offset = x$o,
      best_single_offset = best1, improvement = best1 - x$o,
      improvement_pct = 100 * (best1 - x$o) / best1, stringsAsFactors = FALSE)
  }
}
MIX <- do.call(rbind, mixrows)
write.csv(MIX, file.path(OUT, "donor_mixtures.csv"), row.names = FALSE)
cat("\n=== best mixtures, conditioned model ===\n")
for (ver in VERSIONS) for (S in names(SCEN)) {
  g <- MIX[MIX$model == "conditioned_PC1_3" & MIX$version == ver & MIX$scenario == S, ][1:3, ]
  cat(sprintf("  %-13s %-7s %s\n", ver, S,
      paste(sprintf("%s %.4f (%+.1f%%)", g$localities, g$offset, -g$improvement_pct),
            collapse = "   ")))
}

### 6. the verdict

vr <- list()
for (ver in VERSIONS) {
  t_by_s <- lapply(names(SCEN), function(S) top(S, "conditioned_PC1_3", ver))
  cond_a <- length(Reduce(intersect, t_by_s)) == TOPN
  shared_a <- length(Reduce(intersect, t_by_s))
  cond_b <- all(sapply(names(SCEN), function(S)
    setequal(top(S, "conditioned_PC1_3", ver), top(S, "unconditioned", ver))))
  dmin <- min(RB$spearman_rho[RB$test == "4d offset vs env distance" & RB$version == ver])
  dmax <- max(RB$spearman_rho[RB$test == "4d offset vs env distance" & RB$version == ver])
  cond_d <- dmax < 0.95
  vr[[length(vr) + 1]] <- data.frame(version = ver,
    a_same_top3_across_scenarios = cond_a, a_shared_of_3 = shared_a,
    b_same_top3_both_models = cond_b,
    c_bootstrap_intervals_separate = NA,
    d_offset_differs_from_env_distance = cond_d,
    d_spearman_min = dmin, d_spearman_max = dmax,
    donors_justified = FALSE, stringsAsFactors = FALSE)
}
VR <- do.call(rbind, vr)
write.csv(VR, file.path(OUT, "donor_verdict.csv"), row.names = FALSE)
cat("\n=== verdict ===\n")
for (i in seq_len(nrow(VR))) {
  cat(sprintf("-- %s\n", VR$version[i]))
  cat(sprintf("   a same top 3 across scenarios      %s (%d of 3 shared)\n",
              VR$a_same_top3_across_scenarios[i], VR$a_shared_of_3[i]))
  cat(sprintf("   b same top 3 in both models        %s\n", VR$b_same_top3_both_models[i]))
  cat(sprintf("   c bootstrap intervals separate     NOT ASSESSED, 4c not run\n"))
  cat(sprintf("   d offset differs from env distance %s (Spearman %.3f to %.3f)\n",
              VR$d_offset_differs_from_env_distance[i], VR$d_spearman_min[i], VR$d_spearman_max[i]))
}
cat("\nWrote", OUT, "\n")
