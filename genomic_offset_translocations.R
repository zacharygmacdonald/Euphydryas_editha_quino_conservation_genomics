###  genomic_offset_translocations.R. Genomic offset for the actual translocation pairs: Anza to
### Hidden Valley, and McMillan to seven recipients.
### NOTHING IS REFITTED. The RDA from gea_rda_lfmm.R and the canonical coefficients, axis
### count, axis weights and standardisation from genomic_offset_future_climate.R are used as they stand.
### The script stops unless it reproduces genomic_offset_future_climate.R's published climate offsets.
### THE OFFSET, REPURPOSED SPATIALLY. 16 measures the distance in the
### constrained ordination between a locality's position under present climate
### and under future climate. Here the recipient's PRESENT environment replaces
### future climate, so the quantity is how far a recipient's environment sits
### from the source's, in the units the genotype-environment model says matter.
### That is the forward offset used for assisted gene flow. It is symmetric in
### the two environments.
### THE SOURCE POSITION IS THE SAMPLED COORDINATE, not the coordinate in the
### permit documents. Anza as stated is 0.64 km from where Q21 was sampled,
### about two pixels at 300 m. The source's position has to be the one tied to
### real genotypes for it to mean a source population rather than a point on a
### map. Both extractions are written out so the difference is visible.
### STANDARDISATION IS THE RDA'S OWN, the mean and standard deviation across
### the 59 individuals. That weights localities by sample size, which an
### unweighted locality mean would not, and restandardising would move every
### position.
### TWO MODELS, AND THE GAP BETWEEN THEM IS THE POINT. Anza to Hidden Valley
### crosses the county line; all seven McMillan pairs stay inside San Diego.
### The county line is this dataset's main axis of structure, so the
### unconditioned model's offset for the Anza pair carries county ancestry as
### well as environment. The model conditioned on the first three genotype PCs
### removes that axis. The difference between the two is the size of the
### confound, and neither number means much alone.
### Elevation is not extracted. There is no DEM in this project, and elevation
### is not one of the seven RDA predictors, so it plays no part in the offset.
### Usage: Rscript genomic_offset_translocations.R OUT_DIR

suppressPackageStartupMessages({library(terra)})
BASE <- Sys.getenv("BASE", "..")
INPUTS <- Sys.getenv("INPUTS", "inputs")
V2   <- file.path(BASE, "outputs/v2")
args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("usage: genomic_offset_translocations.R OUT_DIR")
OUT <- args[1]; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

SDM <- Sys.getenv("SDM_DIR", "../sdm")
PRESENT <- file.path(SDM, "ccgp/predictors/final_predictors/climatena_300m_reduced.tif")
SCEN <- c(ssp245 = file.path(SDM, "climatena_data/ssp245_2071-2100.tif"),
          ssp370 = file.path(SDM, "climatena_data/ssp370_2071-2100.tif"),
          ssp585 = file.path(SDM, "climatena_data/ssp585_2071-2100.tif"))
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
### as a CSV with columns site, role, lat, lon, in that order, the two
### sources first and the recipients after.
SITES <- read.csv(Sys.getenv("SITES_FILE", file.path(INPUTS, "translocation_sites.csv")),
                  stringsAsFactors = FALSE)
PAIRS <- rbind(
  data.frame(source_site = "Anza", source_locality = "Q21",
             recipient = "Hidden Valley", stringsAsFactors = FALSE),
  data.frame(source_site = "McMillan", source_locality = "Q10",
             recipient = SITES$site[SITES$role == "recipient"], stringsAsFactors = FALSE))

### the fit, and genomic_offset_future_climate.R's standardisation

gea <- readRDS(file.path(V2, "GEA/quino_gea.rds"))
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

naxes <- sum(gea$part_axis[["Pr(>F)"]] < 0.05, na.rm = TRUE); if (naxes < 1) naxes <- 1
ev <- as.numeric(gea$eig_prop)[seq_len(naxes)]
W <- if (all(is.finite(ev)) && sum(ev) > 0) ev / sum(ev) else rep(1, naxes)
MODELS <- list(unconditioned = gea$coef_full, conditioned_PC1_3 = gea$coef_part)
posf <- function(B, Z) {
  keep <- intersect(rownames(B), colnames(Z))
  as.matrix(Z[, keep, drop = FALSE]) %*% B[keep, seq_len(min(naxes, ncol(B))), drop = FALSE]
}
wd <- function(A, b) sqrt(as.numeric(((A - matrix(b, nrow(A), length(b), byrow = TRUE))^2) %*%
                                     W[seq_len(length(b))]))
cat(sprintf("axes %d, weights %s\nconditioned adj R2 %.5f, unconditioned %.5f\n",
            naxes, paste(round(W, 4), collapse = ", "),
            gea$part_r2$adj.r.squared, gea$rda_r2$adj.r.squared))

### genomic_offset_future_climate.R's published offsets must come back out
chk <- read.csv(file.path(V2, "offset/offset_by_individual.csv"), stringsAsFactors = FALSE)
chk <- chk[match(gea$samples, chk$sample), ]
P_now_i <- posf(gea$coef_part, Zi)
for (S in names(SCEN)) {
  Zf <- scale(terra::extract(build_future(SCEN[[S]]), ptsI)[, -1], center = ctr, scale = sdv)
  mine <- sqrt(as.numeric(((posf(gea$coef_part, Zf) - P_now_i)^2) %*% W))
  d <- max(abs(mine - chk[[paste0("offset_", S)]]))
  cat(sprintf("  %s reproduces 16 to %.3e\n", S, d))
  if (d > 1e-8) stop("the offsets here do not reproduce 16's")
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

### written out: raw and standardised, for the sites and for the two source
### localities as sampled, so the permit against sampled difference is visible
envout <- rbind(
  data.frame(site = SITES$site, role = SITES$role, lat = SITES$lat, lon = SITES$lon,
             locality = NA_character_, env_s, stringsAsFactors = FALSE),
  data.frame(site = c("Anza", "McMillan"), role = "source, as sampled",
             lat = meta$lat[match(c("Q21", "Q10"), loc)],
             lon = meta$lon[match(c("Q21", "Q10"), loc)],
             locality = c("Q21", "Q10"),
             env_ind[match(c("Q21", "Q10"), loc), ], stringsAsFactors = FALSE))
names(envout)[6:12] <- names(USE)
zs <- rbind(Zs, Zl[c("Q21", "Q10"), , drop = FALSE])
colnames(zs) <- paste0("z_", names(USE))
envout <- cbind(envout, zs)
write.csv(envout, file.path(OUT, "translocation_environment.csv"), row.names = FALSE)

### offsets

eudist <- function(a, b) sqrt(sum((a - b)^2))
rows <- list()
for (mn in names(MODELS)) {
  B <- MODELS[[mn]]
  Pl <- posf(B, Zl); rownames(Pl) <- LOCS
  Ps <- posf(B, Zs); rownames(Ps) <- SITES$site

  ### the reference distribution: every distinct pair of the 25 localities.
  ### The offset is symmetric, so ordered pairs would duplicate these.
  ref <- c()
  for (i in seq_len(length(LOCS) - 1)) for (j in (i + 1):length(LOCS))
    ref <- c(ref, wd(matrix(Pl[i, ], 1), Pl[j, ]))

  for (k in seq_len(nrow(PAIRS))) {
    sl <- PAIRS$source_locality[k]; rc <- PAIRS$recipient[k]
    off <- wd(matrix(Pl[sl, ], 1), Ps[rc, ])
    rows[[length(rows) + 1]] <- data.frame(
      pair = sprintf("%s to %s", PAIRS$source_site[k], rc),
      source_site = PAIRS$source_site[k], source_locality = sl, recipient = rc,
      crosses_county_line = PAIRS$source_site[k] == "Anza",
      model = mn, offset = off,
      percentile_in_locality_pairs = 100 * mean(ref <= off),
      reference_pairs = length(ref),
      env_distance_standardised = eudist(Zl[sl, ], Zs[rc, ]),
      stringsAsFactors = FALSE)
  }
  cat(sprintf("\n=== %s ===\n", mn))
  cat(sprintf("  reference: %d locality pairs, offset %.4f to %.4f\n",
              length(ref), min(ref), max(ref)))
  for (r in rows[sapply(rows, function(x) x$model == mn)])
    cat(sprintf("  %-32s offset %.4f  %5.1fth pct  env dist %.3f%s\n",
                r$pair, r$offset, r$percentile_in_locality_pairs,
                r$env_distance_standardised,
                if (r$crosses_county_line) "   crosses the county line" else ""))
}
OFF <- do.call(rbind, rows)

### the existing climate offsets for the two sources
cl <- read.csv(file.path(V2, "offset/offset_by_locality.csv"), stringsAsFactors = FALSE)
cl <- cl[cl$location_ID %in% c("Q21", "Q10"), ]
cat("\n=== existing climate-change offsets, for comparison ===\n")
for (i in seq_len(nrow(cl)))
  cat(sprintf("  %-4s ssp245 %.4f  ssp370 %.4f  ssp585 %.4f\n", cl$location_ID[i],
              cl$offset_ssp245[i], cl$offset_ssp370[i], cl$offset_ssp585[i]))
for (i in seq_len(nrow(cl))) for (S in names(SCEN))
  OFF <- rbind(OFF, data.frame(
    pair = sprintf("%s under %s", cl$location_ID[i], S),
    source_site = ifelse(cl$location_ID[i] == "Q21", "Anza", "McMillan"),
    source_locality = cl$location_ID[i], recipient = paste("future climate,", S),
    crosses_county_line = NA, model = "conditioned_PC1_3, from genomic_offset_future_climate.R",
    offset = cl[[paste0("offset_", S)]][i],
    percentile_in_locality_pairs = NA, reference_pairs = NA,
    env_distance_standardised = NA, stringsAsFactors = FALSE))
write.csv(OFF, file.path(OUT, "translocation_offset.csv"), row.names = FALSE)

### environmental and genetic distance from each source to the sampled
### San Diego localities

sd_loc <- sort(unique(loc[meta$lat < 33.0]))
### the 1 - IBS matrix as PLINK wrote it, which is the same matrix the
### packaging script reformats, read here from its own source so that this
### script does not depend on the packaging step
G <- as.matrix(read.table(file.path(V2, "landscape/quino_ibd.mdist")))
dimnames(G) <- list(read.table(file.path(V2, "landscape/quino_ibd.mdist.id"))[, 2],
                    read.table(file.path(V2, "landscape/quino_ibd.mdist.id"))[, 2])
gl <- function(a, b) {
  ia <- gea$samples[loc == a]; ib <- gea$samples[loc == b]
  mean(G[ia, ib])
}
drows <- list()
for (s in c("Q21", "Q10")) for (t in sd_loc) {
  if (t == s) next
  drows[[length(drows) + 1]] <- data.frame(
    source_locality = s, source_site = ifelse(s == "Q21", "Anza", "McMillan"),
    target_locality = t, env_distance_standardised = eudist(Zl[s, ], Zl[t, ]),
    genetic_distance_1minus_ibs = gl(s, t), stringsAsFactors = FALSE)
}
D <- do.call(rbind, drows)
write.csv(D, file.path(OUT, "translocation_source_to_sandiego.csv"), row.names = FALSE)
cat(sprintf("\n=== source to the %d sampled San Diego localities ===\n", length(sd_loc)))
for (s in c("Q21", "Q10")) {
  g <- D[D$source_locality == s, ]
  cat(sprintf("  %-4s env distance %.3f to %.3f (mean %.3f), 1-IBS %.4f to %.4f (mean %.4f)\n",
              s, min(g$env_distance_standardised), max(g$env_distance_standardised),
              mean(g$env_distance_standardised), min(g$genetic_distance_1minus_ibs),
              max(g$genetic_distance_1minus_ibs), mean(g$genetic_distance_1minus_ibs)))
}
cat("\nWrote", file.path(OUT, "translocation_environment.csv"),
    ", translocation_offset.csv and translocation_source_to_sandiego.csv\n")
