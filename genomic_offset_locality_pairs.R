###  genomic_offset_locality_pairs.R. Two figure inputs: the offset between every pair of sampled
### localities, and the position of every locality and translocation site in
### the constrained ordination.
### NOTHING IS REFITTED. No fitted RDA object was ever saved, so these are
### built from the saved canonical coefficients, which is exactly what the
### offset calculation uses. The script stops unless it reproduces genomic_offset_future_climate.R's
### published climate offsets and genomic_offset_translocations.R's translocation offsets.
### THE SCALING, which is the thing to get right.
### A site's position on constrained axis j is its standardised predictor
### vector times the canonical coefficients: P = Z B[, j]. The offset is NOT
### the plain distance between two such positions. It is weighted by each
### axis's share of the constrained variance:
###     offset = sqrt( sum_j w_j (P1_j - P2_j)^2 )
### so the weights live in the distance, not in the coordinates. A figure
### plotting the raw coordinates and measuring distances off the page would
### therefore not reproduce the offsets.
### Both forms are written. The raw columns RDA1 to RDA4 are the positions as
### the model gives them. The scaled columns RDA1_w to RDA4_w are each
### multiplied by sqrt(w_j), which makes plain Euclidean distance on them
### identically equal to the offset, because
###     sum_j w_j (a_j - b_j)^2 = sum_j (sqrt(w_j) a_j - sqrt(w_j) b_j)^2
### Use the raw columns to show the ordination and the scaled columns for any
### distance read off it.
### THE WEIGHTS COME FROM THE CONDITIONED FIT, for both models. Only one
### eig_prop vector was saved, and genomic_offset_future_climate.R applies it to both the conditioned
### and unconditioned coefficients. That is genomic_offset_future_climate.R's existing behaviour and it is
### reproduced here rather than corrected, because changing it would mean the
### numbers no longer matched the published offsets.
### ANZA AND McMILLAN APPEAR TWICE, and the two are not interchangeable. The
### rows named Anza and McMillan are the permit coordinates. The offsets in genomic_offset_translocations.R
### were computed from the SAMPLED coordinates, which are the rows Q21 and Q10
### among the localities, because a source's position has to be the one tied to
### real genotypes. Anza as given in the permit is 0.64 km from where Q21 was
### sampled, about two pixels at 300 m.
### Usage: Rscript genomic_offset_locality_pairs.R OUT_DIR

suppressPackageStartupMessages({library(terra)})
BASE <- Sys.getenv("BASE", "..")
INPUTS <- Sys.getenv("INPUTS", "inputs")
V2   <- file.path(BASE, "outputs/v2")
args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("usage: genomic_offset_locality_pairs.R OUT_DIR")
OUT <- args[1]; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

SDM <- Sys.getenv("SDM_DIR", "../sdm")
PRESENT <- file.path(SDM, "ccgp/predictors/final_predictors/climatena_300m_reduced.tif")
SCEN <- c(ssp245 = file.path(SDM, "climatena_data/ssp245_2071-2100.tif"),
          ssp370 = file.path(SDM, "climatena_data/ssp370_2071-2100.tif"),
          ssp585 = file.path(SDM, "climatena_data/ssp585_2071-2100.tif"))
USE <- c(continentality = "Normal_1991_2020_TD", temp_winter = "Normal_1991_2020_Tave_wt",
         temp_summer = "Normal_1991_2020_Tave_sm", precip_winter = "Normal_1991_2020_PPT_wt",
         precip_summer = "Normal_1991_2020_PPT_sm", EVI_median = "EVI",
         heatload = "heatload_unmasked")
CMAP <- c(continentality = "TD", temp_winter = "Tave_wt", temp_summer = "Tave_sm",
          precip_winter = "PPT_wt", precip_summer = "PPT_sm")
NAX <- 4
LAT_CUT <- 33.0

### the translocation sites, WGS84. The coordinates are withheld from the
### public repository because they locate an endangered species. Supply them
### as a CSV with columns site, lat, lon, the two sources first.
SITES <- read.csv(Sys.getenv("SITES_FILE", file.path(INPUTS, "translocation_sites.csv")),
                  stringsAsFactors = FALSE)[, c("site", "lat", "lon")]

### the fit, and genomic_offset_future_climate.R's standardisation

gea <- readRDS(file.path(V2, "GEA/quino_gea.rds"))
present <- rast(PRESENT)[[USE]]; names(present) <- names(USE)
meta <- read.csv(file.path(BASE, "Euphydryas_metadata_vcf_order.csv"), stringsAsFactors = FALSE)
meta$sample <- trimws(meta$sample); meta <- meta[match(gea$samples, meta$sample), ]
stopifnot(identical(meta$sample, gea$samples))
ptsI <- terra::project(vect(meta, geom = c("lon", "lat"), crs = "EPSG:4326", keepgeom = TRUE),
                       crs(present))
env_ind <- terra::extract(present, ptsI)[, -1]
ctr <- colMeans(env_ind); sdv <- apply(env_ind, 2, sd)
Zi <- scale(env_ind, center = ctr, scale = sdv)

naxes <- sum(gea$part_axis[["Pr(>F)"]] < 0.05, na.rm = TRUE); if (naxes < 1) naxes <- 1
stopifnot(naxes == NAX)
ev <- as.numeric(gea$eig_prop)[seq_len(NAX)]
W  <- ev / sum(ev)
SW <- sqrt(W)
MODELS <- list(conditioned_PC1_3 = gea$coef_part, unconditioned = gea$coef_full)
posf <- function(B, Z) {
  keep <- intersect(rownames(B), colnames(Z))
  as.matrix(Z[, keep, drop = FALSE]) %*% B[keep, seq_len(NAX), drop = FALSE]
}
wd1 <- function(a, b) sqrt(sum(W * (a - b)^2))
cat(sprintf("axes %d, weights %s\n", NAX, paste(round(W, 6), collapse = ", ")))

### genomic_offset_future_climate.R's published offsets must come back out
chk <- read.csv(file.path(V2, "offset/offset_by_individual.csv"), stringsAsFactors = FALSE)
chk <- chk[match(gea$samples, chk$sample), ]
Pn_i <- posf(gea$coef_part, Zi)
for (S in names(SCEN)) {
  pr <- rast(SCEN[[S]]); cl <- pr[[CMAP]]; names(cl) <- names(CMAP)
  fut <- c(cl, present[[setdiff(names(USE), names(CMAP))]])[[names(USE)]]
  Zf <- scale(terra::extract(fut, ptsI)[, -1], center = ctr, scale = sdv)
  d <- max(abs(sqrt(as.numeric(((posf(gea$coef_part, Zf) - Pn_i)^2) %*% W)) -
               chk[[paste0("offset_", S)]]))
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
ef <- file.path(INPUTS, "locality_elevations.tsv")
if (file.exists(ef)) {
  e <- read.delim(ef, header = FALSE, stringsAsFactors = FALSE)
  m <- match(LOCS, e[[1]]); elev[!is.na(m)] <- e[[2]][m[!is.na(m)]]
}
county <- sapply(LOCS, function(l) if (mean(meta$lat[loc == l]) >= LAT_CUT) "Riverside" else "SanDiego")

### rda_site_positions.csv

prows <- list()
for (mn in names(MODELS)) {
  B <- MODELS[[mn]]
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

Pl <- lapply(MODELS, function(B) { P <- posf(B, Zl); rownames(P) <- LOCS; P })
rows <- list()
for (i in seq_len(length(LOCS) - 1)) for (j in (i + 1):length(LOCS)) {
  a <- LOCS[i]; b <- LOCS[j]
  rows[[length(rows) + 1]] <- data.frame(
    loc1 = a, loc2 = b, county1 = county[[a]], county2 = county[[b]],
    pair_type = if (county[[a]] != county[[b]]) "between"
                else if (county[[a]] == "Riverside") "within_Riverside" else "within_SanDiego",
    elev1 = unname(elev[a]), elev2 = unname(elev[b]),
    offset_conditioned = wd1(Pl$conditioned_PC1_3[a, ], Pl$conditioned_PC1_3[b, ]),
    offset_unconditioned = wd1(Pl$unconditioned[a, ], Pl$unconditioned[b, ]),
    env_distance = sqrt(sum((Zl[a, ] - Zl[b, ])^2)), stringsAsFactors = FALSE)
}
PAIRS <- do.call(rbind, rows)
write.csv(PAIRS, file.path(OUT, "locality_pair_offsets.csv"), row.names = FALSE)
cat(sprintf("locality_pair_offsets.csv: %d rows\n", nrow(PAIRS)))
cat("  pair types:", paste(sprintf("%s %d", names(table(PAIRS$pair_type)),
                                   as.integer(table(PAIRS$pair_type))), collapse = ", "), "\n")

### the check: Anza to Hidden Valley, from both files, against genomic_offset_translocations.R

pub <- read.csv(file.path(V2, "translocation_offset/translocation_offset.csv"),
                stringsAsFactors = FALSE)
pub <- pub[pub$pair == "Anza to Hidden Valley", ]
cat("\n=== Anza to Hidden Valley ===\n")
bad <- 0
for (mn in names(MODELS)) {
  want <- pub$offset[pub$model == mn]
  ### from rda_site_positions.csv: weighted distance on the raw columns, and
  ### plain Euclidean on the scaled columns, between Q21 and Hidden Valley
  q <- POS[POS$site == "Q21" & POS$model == mn, ]
  h <- POS[POS$site == "Hidden Valley" & POS$model == mn, ]
  raw <- sqrt(sum(W * (unlist(q[paste0("RDA", 1:NAX)]) - unlist(h[paste0("RDA", 1:NAX)]))^2))
  scl <- sqrt(sum((unlist(q[paste0("RDA", 1:NAX, "_w")]) -
                   unlist(h[paste0("RDA", 1:NAX, "_w")]))^2))
  cat(sprintf("  %-18s published %.6f | positions, weighted %.6f | positions, Euclidean on scaled %.6f\n",
              mn, want, raw, scl))
  if (abs(raw - want) > 1e-9 || abs(scl - want) > 1e-9) bad <- bad + 1
}
### and the same pair's place in locality_pair_offsets.csv: Q21 is a locality,
### Hidden Valley is not, so the pair itself is not a row there. What IS
### checkable is that the two files use one scale, shown by a locality pair.
tp <- PAIRS[PAIRS$loc1 == "Q21" & PAIRS$loc2 == "Q10", ]
if (!nrow(tp)) tp <- PAIRS[PAIRS$loc1 == "Q10" & PAIRS$loc2 == "Q21", ]
for (mn in names(MODELS)) {
  a <- Pl[[mn]]["Q21", ]; b <- Pl[[mn]]["Q10", ]
  fromfile <- tp[[if (mn == "conditioned_PC1_3") "offset_conditioned" else "offset_unconditioned"]]
  q <- POS[POS$site == "Q21" & POS$model == mn, ]; o <- POS[POS$site == "Q10" & POS$model == mn, ]
  viapos <- sqrt(sum((unlist(q[paste0("RDA", 1:NAX, "_w")]) -
                      unlist(o[paste0("RDA", 1:NAX, "_w")]))^2))
  cat(sprintf("  Q21 to Q10, %-18s pair file %.6f | from positions %.6f %s\n",
              mn, fromfile, viapos, if (abs(fromfile - viapos) < 1e-9) "match" else "DIFFER"))
  if (abs(fromfile - viapos) > 1e-9) bad <- bad + 1
}
if (bad) stop(bad, " checks failed") else cat("\nall checks pass\n")

writeLines(c(
"# RDA figure inputs: the scaling", "",
"Written by `genomic_offset_locality_pairs.R`. Nothing was refitted; no fitted",
"RDA object was ever saved, so these come from the saved canonical coefficients,",
"which is what the offset calculation itself uses.", "",
"## Positions", "",
"A site's position on constrained axis j is its standardised predictor vector",
"times the canonical coefficients. Predictors are standardised on the centre and",
"scale of the 59 individuals, which is what the RDA was fitted on; localities are",
"the mean of their individuals, so localities with more individuals carry more",
"weight, exactly as in the fit.", "",
"## The weights are in the distance, not the coordinates", "",
"The offset is `sqrt(sum_j w_j (P1_j - P2_j)^2)`, weighted by each axis's share of",
"constrained variance. Distances measured off a plot of the raw coordinates would",
"therefore NOT equal the offsets. Both forms are given:", "",
"- `RDA1` to `RDA4`: positions as the model gives them. Use these to draw the ordination.",
"- `RDA1_w` to `RDA4_w`: each multiplied by `sqrt(w_j)`. Plain Euclidean distance on",
"  these is identically the offset, since",
"  `sum_j w_j (a_j - b_j)^2 = sum_j (sqrt(w_j) a_j - sqrt(w_j) b_j)^2`.", "",
sprintf("Four axes, weights %s, from the conditioned fit.", paste(round(W, 6), collapse = ", ")),
"genomic_offset_future_climate.R applies that one weight vector to both models, and that is reproduced here",
"rather than corrected, because changing it would break agreement with the",
"published offsets.", "",
"## Anza and McMillan appear twice", "",
"The rows named `Anza` and `McMillan` are the permit coordinates. The published",
"offsets were computed from the SAMPLED coordinates, which are localities `Q21`",
"and `Q10`. Anza as given in the permit is 0.64 km from where Q21 was sampled,",
"about two pixels at 300 m. Use Q21 and Q10 to reproduce the offsets.", "",
"## Caveat", "",
"The conditioned model explains 0.66% of genetic variation and the unconditioned",
"2.03%. Offset is unvalidated against fitness."),
  file.path(OUT, "rda_figure_inputs_README.md"))
cat("\nWrote", file.path(OUT, "rda_site_positions.csv"),
    ", locality_pair_offsets.csv and rda_figure_inputs_README.md\n")
