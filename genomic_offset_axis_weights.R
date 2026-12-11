###  genomic_offset_axis_weights.R. Two corrections to the genomic offset.
### THE BUG. genomic_offset_future_climate.R computes three offset variants per scenario. The
### unconditioned variant uses the unconditioned model's canonical
### coefficients, coef_full, but weights its axes with eig_prop, which is the
### share of constrained variance from the CONDITIONED fit, and takes its axis
### count from part_axis, the conditioned fit's axis test. So the unconditioned
### offsets were computed with another model's axis weights. The conditioned
### offsets, which are what the paper reports, were always correct.
### WHY THE WEIGHTS WERE NOT AVAILABLE. gea_rda_lfmm.R saved only the conditioned
### fit's eigenvalue proportions, and never saved either fitted RDA object, so
### 16 had nothing else to use. This script refits both models to recover the
### unconditioned model's own eigenvalues, saves both fitted objects so this
### cannot recur, and recomputes every unconditioned offset.
### THE AXIS COUNT STILL COMES FROM THE CONDITIONED FIT, deliberately.
### Determining how many of the unconditioned model's axes are significant
### would need permutation tests, which were excluded. Four axes are therefore
### used for both models, and only the weights differ. That is a choice, not a
### derivation, and it is recorded here rather than buried.
### THE SECOND CHANGE, which is not a bug. The translocation offsets in genomic_offset_translocations.R
### placed the Anza and McMillan sources at the coordinates of the sampled
### localities Q21 and Q10, on the argument that a source's position should be
### tied to real genotypes. They are now placed at the permit coordinates and
### their environment extracted exactly as for the recipient sites, which makes
### all nine translocation sites consistent with one another. Anza moves 0.64
### km, about two pixels at 300 m; McMillan moves 0.03 km. The locality pair
### offsets and the climate offsets stay on the sampled localities.
### WHAT IS LEFT ALONE. Every conditioned climate offset and every conditioned
### locality pair offset keeps its published value, and the script verifies
### that rather than trusting it.
### Usage: Rscript genomic_offset_axis_weights.R OUT_DIR

suppressPackageStartupMessages({library(terra); library(vegan); library(genio)})
BASE <- Sys.getenv("BASE", "..")
INPUTS <- Sys.getenv("INPUTS", "inputs")
V2   <- file.path(BASE, "outputs/v2")
args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("usage: genomic_offset_axis_weights.R OUT_DIR")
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
N_PC <- 3; THIN_BP <- 6000; NAX <- 4; LAT_CUT <- 33.0
TOL <- 1e-8

### the translocation sites, WGS84. The coordinates are withheld from the
### public repository because they locate an endangered species. Supply them
### as a CSV with columns site, lat, lon, the two sources first.
SITES <- read.csv(Sys.getenv("SITES_FILE", file.path(INPUTS, "translocation_sites.csv")),
                  stringsAsFactors = FALSE)[, c("site", "lat", "lon")]
PAIRS <- rbind(
  data.frame(source_site = "Anza", recipient = "Hidden Valley", stringsAsFactors = FALSE),
  data.frame(source_site = "McMillan", recipient = SITES$site[3:9], stringsAsFactors = FALSE))

### rebuild gea_rda_lfmm.R's RDA inputs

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
ei <- as.data.frame(scale(as.data.frame(Zi)))     # 11 re-standardises within the subset

d  <- read_plink(file.path(V2, "GEA/quino_gea"))
X  <- t(d$X)
dp <- read_plink(file.path(V2, "GEA/quino_gea_pruned"))
Xp <- t(dp$X)[rownames(X), , drop = FALSE]
Xp_cc <- Xp[, colSums(is.na(Xp)) == 0, drop = FALSE]
cm <- colMeans(Xp, na.rm = TRUE)
na_idx <- which(is.na(Xp), arr.ind = TRUE)
if (nrow(na_idx)) Xp[na_idx] <- cm[na_idx[, 2]]
Xp <- Xp[, apply(Xp, 2, var) > 0, drop = FALSE]
pc <- prcomp(Xp, center = TRUE, scale. = FALSE)
pci <- as.data.frame(pc$x[, seq_len(N_PC), drop = FALSE]); names(pci) <- paste0("PC", seq_len(N_PC))

Xp_i <- Xp_cc[, apply(Xp_cc, 2, function(v) var(v) > 0), drop = FALSE]
bim <- dp$bim[match(colnames(Xp_i), dp$bim$id), c("chr", "pos")]
ord <- order(bim$chr, bim$pos)
keep_thin <- logical(nrow(bim)); last_chr <- NA; last_pos <- -Inf
for (k in ord) if (!identical(bim$chr[k], last_chr) || bim$pos[k] - last_pos >= THIN_BP) {
  keep_thin[k] <- TRUE; last_chr <- bim$chr[k]; last_pos <- bim$pos[k] }
Xp_i <- Xp_i[, keep_thin, drop = FALSE]
cat(sprintf("RDA input: %d individuals x %d loci\n", nrow(Xp_i), ncol(Xp_i)))
if (ncol(Xp_i) != length(gea$rda_loci))
  stop("the rebuilt RDA locus set has ", ncol(Xp_i), " loci, saved has ", length(gea$rda_loci))

### refit, no permutations

rda_full <- rda(Xp_i ~ ., data = ei)
dat  <- cbind(ei, pci)
form <- as.formula(paste("Xp_i ~", paste(names(ei), collapse = " + "),
                         "+ Condition(", paste(names(pci), collapse = " + "), ")"))
rda_part <- rda(form, data = dat)

cat("\n=== does the conditioned refit reproduce what was saved? ===\n")
chkv <- function(lbl, a, b) {
  dd <- max(abs(as.numeric(a) - as.numeric(b)))
  cat(sprintf("  %-26s largest difference %.3e %s\n", lbl, dd,
              if (dd <= TOL) "" else "   DIFFERS"))
  dd
}
bad <- 0
cf <- coef(rda_part)
bad <- bad + (chkv("coef_part", cf[rownames(gea$coef_part), ], gea$coef_part) > TOL)
ss <- scores(rda_part, display = "sites", scaling = 3)
bad <- bad + (chkv("site_scores", ss[, seq_len(ncol(gea$site_scores))], gea$site_scores) > TOL)
bs <- scores(rda_part, display = "bp", scaling = 3)
bad <- bad + (chkv("bp_scores", bs[, seq_len(ncol(gea$bp_scores))], gea$bp_scores) > TOL)
ep <- summary(rda_part)$cont$importance[2, ]
bad <- bad + (chkv("eig_prop", ep, gea$eig_prop) > TOL)

W_cond <- as.numeric(gea$eig_prop)[seq_len(NAX)]; W_cond <- W_cond / sum(W_cond)
W_unc  <- summary(rda_full)$cont$importance[2, seq_len(NAX)]; W_unc <- as.numeric(W_unc / sum(W_unc))
cat(sprintf("\n  conditioned weights   %s\n  unconditioned weights %s\n",
            paste(sprintf("%.6f", W_cond), collapse = ", "),
            paste(sprintf("%.6f", W_unc),  collapse = ", ")))

posf <- function(B, Z) { k <- intersect(rownames(B), colnames(Z))
  as.matrix(Z[, k, drop = FALSE]) %*% B[k, seq_len(NAX), drop = FALSE] }
wd1 <- function(a, b, W) sqrt(sum(W * (a - b)^2))

loc <- meta$location_ID
Zl <- t(sapply(split(seq_len(nrow(Zi)), loc), function(i) colMeans(Zi[i, , drop = FALSE])))
colnames(Zl) <- colnames(Zi); LOCS <- rownames(Zl)
ptsS <- terra::project(vect(SITES, geom = c("lon", "lat"), crs = "EPSG:4326", keepgeom = TRUE),
                       crs(present))
env_s <- terra::extract(present, ptsS)[, -1]
if (any(is.na(env_s))) stop("a translocation site has no raster data")
Zs <- scale(env_s, center = ctr, scale = sdv); rownames(Zs) <- SITES$site

### the 0.326 check, on the sampled coordinate and the conditioned model
Plc <- posf(gea$coef_part, Zl); rownames(Plc) <- LOCS
Psc <- posf(gea$coef_part, Zs); rownames(Psc) <- SITES$site
got <- wd1(Plc["Q21", ], Psc["Hidden Valley", ], W_cond)
cat(sprintf("\n  Anza to Hidden Valley, conditioned, sampled coordinate: %.6f (expected 0.325778)\n", got))
bad <- bad + (abs(got - 0.325778) > 1e-6)
if (bad) stop(bad, " verification check(s) failed; nothing written")
cat("  all verification checks pass\n")

saveRDS(rda_full, file.path(OUT, "rda_unconditioned.rds"))
saveRDS(rda_part, file.path(OUT, "rda_conditioned_PC1_3.rds"))
saveRDS(list(conditioned = W_cond, unconditioned = W_unc, axes = NAX,
             axis_count_source = "conditioned fit's axis test; permutation tests were excluded"),
        file.path(OUT, "offset_axis_weights.rds"))

### recompute

MODW <- list(conditioned_PC1_3 = list(B = gea$coef_part, W = W_cond),
             unconditioned     = list(B = gea$coef_full, W = W_unc))

### 1. climate offsets, per individual and per locality
old_i <- read.csv(file.path(V2, "offset/offset_by_individual.csv"), stringsAsFactors = FALSE)
old_i <- old_i[match(gea$samples, old_i$sample), ]
new_i <- old_i
Pi_c <- posf(gea$coef_part, Zi); Pi_u <- posf(gea$coef_full, Zi)
for (S in names(SCEN)) {
  pr <- rast(SCEN[[S]]); cl <- pr[[CMAP]]; names(cl) <- names(CMAP)
  fut <- c(cl, present[[setdiff(names(USE), names(CMAP))]])[[names(USE)]]
  Zf <- scale(terra::extract(fut, ptsI)[, -1], center = ctr, scale = sdv)
  cnd <- sqrt(as.numeric(((posf(gea$coef_part, Zf) - Pi_c)^2) %*% W_cond))
  if (max(abs(cnd - old_i[[paste0("offset_", S)]])) > TOL)
    stop("the conditioned climate offsets changed, which they must not")
  new_i[[paste0("offset_", S, "_uncond")]] <-
    sqrt(as.numeric(((posf(gea$coef_full, Zf) - Pi_u)^2) %*% W_unc))
}
write.csv(new_i, file.path(OUT, "offset_by_individual_corrected.csv"), row.names = FALSE)
agg <- function(df) {
  num <- grep("^offset_", names(df), value = TRUE)
  o <- aggregate(df[num], by = list(location_ID = df$location_ID), FUN = mean)
  o[order(o$location_ID), ]
}
new_l <- agg(new_i); old_l <- read.csv(file.path(V2, "offset/offset_by_locality.csv"),
                                       stringsAsFactors = FALSE)
write.csv(new_l, file.path(OUT, "offset_by_locality_corrected.csv"), row.names = FALSE)

### 2. locality pair offsets, unconditioned column corrected
elev <- setNames(rep(NA_real_, length(LOCS)), LOCS)
ef <- file.path(INPUTS, "locality_elevations.tsv")
if (file.exists(ef)) { e <- read.delim(ef, header = FALSE, stringsAsFactors = FALSE)
  m <- match(LOCS, e[[1]]); elev[!is.na(m)] <- e[[2]][m[!is.na(m)]] }
county <- sapply(LOCS, function(l) if (mean(meta$lat[loc == l]) >= LAT_CUT) "Riverside" else "SanDiego")
Plu <- posf(gea$coef_full, Zl); rownames(Plu) <- LOCS
oldp <- read.csv(file.path(V2, "rda_figure_inputs/locality_pair_offsets.csv"),
                 stringsAsFactors = FALSE)
rows <- list()
for (i in seq_len(length(LOCS) - 1)) for (j in (i + 1):length(LOCS)) {
  a <- LOCS[i]; b <- LOCS[j]
  rows[[length(rows) + 1]] <- data.frame(
    loc1 = a, loc2 = b, county1 = county[[a]], county2 = county[[b]],
    pair_type = if (county[[a]] != county[[b]]) "between"
                else if (county[[a]] == "Riverside") "within_Riverside" else "within_SanDiego",
    elev1 = unname(elev[a]), elev2 = unname(elev[b]),
    offset_conditioned = wd1(Plc[a, ], Plc[b, ], W_cond),
    offset_unconditioned = wd1(Plu[a, ], Plu[b, ], W_unc),
    env_distance = sqrt(sum((Zl[a, ] - Zl[b, ])^2)), stringsAsFactors = FALSE)
}
newp <- do.call(rbind, rows)
if (max(abs(newp$offset_conditioned - oldp$offset_conditioned)) > TOL)
  stop("the conditioned pair offsets changed, which they must not")
write.csv(newp, file.path(OUT, "locality_pair_offsets.csv"), row.names = FALSE)

### 3. translocation offsets, permit coordinates for the sources
oldt <- read.csv(file.path(V2, "translocation_offset/translocation_offset.csv"),
                 stringsAsFactors = FALSE)
trows <- list(); cmp <- list()
for (mn in names(MODW)) {
  B <- MODW[[mn]]$B; Wm <- MODW[[mn]]$W
  Pl <- posf(B, Zl); rownames(Pl) <- LOCS
  Ps <- posf(B, Zs); rownames(Ps) <- SITES$site
  ref <- c()
  for (i in seq_len(length(LOCS) - 1)) for (j in (i + 1):length(LOCS))
    ref <- c(ref, wd1(Pl[i, ], Pl[j, ], Wm))
  for (k in seq_len(nrow(PAIRS))) {
    ss <- PAIRS$source_site[k]; rc <- PAIRS$recipient[k]
    off <- wd1(Ps[ss, ], Ps[rc, ], Wm)
    ed  <- sqrt(sum((Zs[ss, ] - Zs[rc, ])^2))
    pr  <- 100 * mean(ref <= off)
    lab <- sprintf("%s to %s", ss, rc)
    trows[[length(trows) + 1]] <- data.frame(
      pair = lab, source_site = ss, source_coordinate = "permit", recipient = rc,
      crosses_county_line = ss == "Anza", model = mn, offset = off,
      percentile_in_locality_pairs = pr, reference_pairs = length(ref),
      env_distance_standardised = ed, stringsAsFactors = FALSE)
    o <- oldt[oldt$pair == lab & oldt$model == mn, ]
    cmp[[length(cmp) + 1]] <- data.frame(
      pair = lab, model = mn,
      offset_old = if (nrow(o)) o$offset[1] else NA_real_, offset_new = off,
      percentile_old = if (nrow(o)) o$percentile_in_locality_pairs[1] else NA_real_,
      percentile_new = pr,
      env_distance_old = if (nrow(o)) o$env_distance_standardised[1] else NA_real_,
      env_distance_new = ed, stringsAsFactors = FALSE)
  }
}
newt <- do.call(rbind, trows)
### the existing climate offsets for the two source localities, carried along
cl2 <- new_l[new_l$location_ID %in% c("Q21", "Q10"), ]
for (i in seq_len(nrow(cl2))) for (S in names(SCEN)) for (mn in names(MODW)) {
  col <- if (mn == "conditioned_PC1_3") paste0("offset_", S) else paste0("offset_", S, "_uncond")
  newt <- rbind(newt, data.frame(
    pair = sprintf("%s under %s", cl2$location_ID[i], S),
    source_site = ifelse(cl2$location_ID[i] == "Q21", "Anza", "McMillan"),
    source_coordinate = "sampled locality", recipient = paste("future climate,", S),
    crosses_county_line = NA, model = mn, offset = cl2[[col]][i],
    percentile_in_locality_pairs = NA, reference_pairs = NA,
    env_distance_standardised = NA, stringsAsFactors = FALSE))
}
write.csv(newt, file.path(OUT, "translocation_offset.csv"), row.names = FALSE)
CMP <- do.call(rbind, cmp)
write.csv(CMP, file.path(OUT, "translocation_offset_old_vs_new.csv"), row.names = FALSE)

### 4. site positions, per-model weights
prows <- list()
for (mn in names(MODW)) {
  B <- MODW[[mn]]$B; sw <- sqrt(MODW[[mn]]$W)
  for (set in c("locality", "site")) {
    Z <- if (set == "locality") Zl else Zs
    P <- posf(B, Z)
    for (i in seq_len(nrow(P))) {
      r <- data.frame(site = rownames(Z)[i],
        site_type = if (set == "locality") "sampled_locality" else "translocation_site",
        model = mn, stringsAsFactors = FALSE)
      for (j in seq_len(NAX)) r[[paste0("RDA", j)]]        <- P[i, j]
      for (j in seq_len(NAX)) r[[paste0("RDA", j, "_w")]]  <- P[i, j] * sw[j]
      prows[[length(prows) + 1]] <- r
    }
  }
}
POS <- do.call(rbind, prows)
write.csv(POS, file.path(OUT, "rda_site_positions.csv"), row.names = FALSE)

### what changed

cat("\n=== translocation offsets, old against new ===\n")
cat(sprintf("  %-32s %-18s %9s %9s %7s %7s\n", "pair", "model", "old", "new", "pct old", "pct new"))
for (i in seq_len(nrow(CMP))) cat(sprintf("  %-32s %-18s %9.4f %9.4f %7.1f %7.1f\n",
  CMP$pair[i], CMP$model[i], CMP$offset_old[i], CMP$offset_new[i],
  CMP$percentile_old[i], CMP$percentile_new[i]))

cat("\n=== unconditioned climate offsets, old against new ===\n")
el <- setNames(elev[new_l$location_ID], new_l$location_ID)
for (S in names(SCEN)) {
  co <- paste0("offset_", S, "_uncond")
  o <- old_l[match(new_l$location_ID, old_l$location_ID), co]; n <- new_l[[co]]
  ro <- cor(o, el, use = "complete.obs"); rn <- cor(n, el, use = "complete.obs")
  cat(sprintf("  %s: mean %.4f -> %.4f   r with elevation %+.4f -> %+.4f\n",
              S, mean(o), mean(n), ro, rn))
}
cat("\n=== conditioned values, which must be unchanged ===\n")
for (S in names(SCEN)) {
  co <- paste0("offset_", S)
  cat(sprintf("  %s mean %.6f, largest change %.3e\n", S, mean(new_l[[co]]),
      max(abs(new_l[[co]] - old_l[match(new_l$location_ID, old_l$location_ID), co]))))
}
cat(sprintf("  locality pair offsets, largest change %.3e\n",
            max(abs(newp$offset_conditioned - oldp$offset_conditioned))))
cat("\nWrote", OUT, "\n")
