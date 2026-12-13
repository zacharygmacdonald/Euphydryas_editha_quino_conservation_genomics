# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# assisted_migration_permutation_null.R. Permutation null for the
# source-mixing result in Table S12: whether the reduction in genomic offset a
# combination of two or three source localities gives over the best single
# source exceeds that under environments permuted among localities, with both
# RDAs refitted per permutation. Also writes the best combination of each size,
# a climate-only analogue, the distance from the refuge target to the hull of
# the sources, and the founder-level offset.
#
# Inputs:  $REFUGIA_TIF (projected refuge raster); $OUT_DIR/GEA/quino_gea.rds,
#          $OUT_DIR/GEA/quino_gea.{bed,bim,fam}, and
#          $OUT_DIR/GEA/quino_gea_pruned.{bed,bim,fam} (from gea_rda_lfmm.sh);
#          $OUT_DIR/source_matching/source_combinations.csv (from
#          assisted_migration_source_combinations.R);
#          inputs/table_S12_published.csv (the published Table S12, checked
#          against the observed reductions); $METADATA;
#          $CLIMATE_DIR/climatena_300m_reduced.tif and
#          $CLIMATE_DIR/ssp245_2071-2100.tif, ssp370_2071-2100.tif, and
#          ssp585_2071-2100.tif
# Outputs: $OUT_DIR/source_matching/source_mixing_combinations.csv,
#          source_mixing_null_test.csv, source_mixing_climate_only.csv,
#          source_target_hull.csv, source_founder_level_offset.csv,
#          source_mixing_null_draws.rds, and
#          source_mixing_identity_permutation.csv
# Usage:   Rscript assisted_migration_permutation_null.R [NPERM]   (NPERM defaults to 999)

### The question. A combination's offset is the offset of its mean climate,
### because the predicted position is linear in the environment. Whenever the
### sources bracket the target, averaging reduces the distance for geometric
### reasons unrelated to the genotypes. The test is whether the observed
### reduction is larger than a random genotype-environment association gives.
###
### The null. Environments are permuted among the 25 localities as whole
### blocks: every individual takes the environment of the locality its own
### locality is mapped to, and both RDAs are refitted, the unconditioned one
### and the one conditioned on the unchanged PC1 to PC3 (the genotype
### principal components belong to the genotypes and are not permuted). Each
### permuted fit is evaluated with the true present climates of the 25 sources
### and the true patch targets, so the permutation changes only the
### coefficients and axis weights.
###
### Units. The observed fit is made on the individual environments
### standardized with the sample center and scale (ctr and sdv), and deltas()
### and Zpatch are in those same units. The permuted environments are built
### from the locality means of those standardized values and are not
### restandardized, so the permuted coefficients apply to deltas() and Zpatch
### exactly as the observed ones do. Individuals at one locality share its
### coordinates and therefore its environment, so the identity permutation
### reproduces the observed fit; the script checks this before running the
### null.
###
### The offset. The construction of assisted_migration_source_combinations.R
### is reused: the same thinned pruned SNP set, the same standardization, PC1
### to PC3 conditioning, the first four constrained axes weighted by each
### model's own share of constrained variance, and the climate-only treatment
### of EVI_median and heatload. Because the climate-only target replaces the
### patch's held predictors with the source's own, their difference is zero, so
###     offset(source) = || (z_source[climate] - z_patch[climate]) B[climate, 1:4] ||_W
### which depends on the five climate columns alone and lets a combination be
### evaluated by averaging its members' climate deltas.
###
### Checks before the null is run, each of which stops the script and writes
### nothing: the search reproduces the combinations
### assisted_migration_source_combinations.R saved; the observed reductions
### reproduce the published Table S12 (read from
### inputs/table_S12_published.csv; the null columns are not compared, since
### they depend on the null); and the identity permutation reproduces the
### observed reductions.
###
### Outputs include the combinations table: the best combination of each
### size, its offset, its reduction against the best single source, the null
### distribution, and the founder-level offset.

suppressPackageStartupMessages({library(terra); library(vegan); library(genio); library(quadprog)})
script_dir <- function() {
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else getwd()
}
REPO        <- script_dir()
DATA_DIR    <- Sys.getenv("DATA_DIR", file.path(REPO, "data"))
OUT_DIR     <- Sys.getenv("OUT_DIR",  file.path(REPO, "results"))
METADATA    <- Sys.getenv("METADATA", file.path(DATA_DIR, "sample_metadata.csv"))
CLIMATE_DIR <- Sys.getenv("CLIMATE_DIR", file.path(DATA_DIR, "climate"))
### The projected refuge raster, from the distribution modeling.
REFUGIA_TIF <- Sys.getenv("REFUGIA_TIF", file.path(DATA_DIR, "refugia_TSS_futures_mess0.tif"))
args <- commandArgs(trailingOnly = TRUE)
OUT   <- file.path(OUT_DIR, "source_matching")
NPERM <- if (length(args) >= 1) as.integer(args[1]) else 999L
SEED  <- 20261204L
### Where assisted_migration_source_combinations.R put its results: the same
### folder, so the two steps chain without configuration.
SOURCE_DIR <- OUT
### The published Table S12, for the check on the observed reductions
S12_CSV <- file.path(REPO, "inputs", "table_S12_published.csv")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

PRESENT <- file.path(CLIMATE_DIR, "climatena_300m_reduced.tif")
SCEN <- c(ssp245 = file.path(CLIMATE_DIR, "ssp245_2071-2100.tif"),
          ssp370 = file.path(CLIMATE_DIR, "ssp370_2071-2100.tif"),
          ssp585 = file.path(CLIMATE_DIR, "ssp585_2071-2100.tif"))
REFUGIA <- REFUGIA_TIF
USE <- c(continentality="Normal_1991_2020_TD", temp_winter="Normal_1991_2020_Tave_wt",
         temp_summer="Normal_1991_2020_Tave_sm", precip_winter="Normal_1991_2020_PPT_wt",
         precip_summer="Normal_1991_2020_PPT_sm", EVI_median="EVI", heatload="heatload_unmasked")
CMAP <- c(continentality="TD", temp_winter="Tave_wt", temp_summer="Tave_sm",
          precip_winter="PPT_wt", precip_summer="PPT_sm")
HELD <- c("EVI_median","heatload"); CLIM <- setdiff(names(USE), HELD)
NAX <- 4; MINCELL <- 3; N_PC <- 3; THIN_BP <- 6000
MODS <- c("conditioned_PC1_3","unconditioned")
TAG <- c(ssp245="SSP245", ssp370="SSP370", ssp585="SSP585")

### inputs, built as gea_rda_lfmm.R and assisted_migration_source_combinations.R build them

gea <- readRDS(file.path(OUT_DIR, "GEA/quino_gea.rds"))
present <- rast(PRESENT)[[USE]]; names(present) <- names(USE)
build_future <- function(f) { pr <- rast(f); cl <- pr[[CMAP]]; names(cl) <- names(CMAP)
  c(cl, present[[HELD]])[[names(USE)]] }
meta <- read.csv(METADATA, stringsAsFactors = FALSE)
meta$sample <- trimws(meta$sample); meta <- meta[match(gea$samples, meta$sample), ]
stopifnot(identical(meta$sample, gea$samples))
ptsI <- terra::project(vect(meta, geom=c("lon","lat"), crs="EPSG:4326", keepgeom=TRUE), crs(present))
env_ind <- terra::extract(present, ptsI)[, -1]
ctr <- colMeans(env_ind); sdv <- apply(env_ind, 2, sd)
Zi <- scale(env_ind, center=ctr, scale=sdv)
loc <- meta$location_ID
Zl <- t(sapply(split(seq_len(nrow(Zi)), loc), function(i) colMeans(Zi[i,,drop=FALSE])))
colnames(Zl) <- names(USE); LOCS <- rownames(Zl); NL <- length(LOCS)

d  <- read_plink(file.path(OUT_DIR,"GEA/quino_gea")); X <- t(d$X)
dp <- read_plink(file.path(OUT_DIR,"GEA/quino_gea_pruned")); Xp <- t(dp$X)[rownames(X),,drop=FALSE]
Xp_cc <- Xp[, colSums(is.na(Xp))==0, drop=FALSE]
cmn <- colMeans(Xp, na.rm=TRUE); nai <- which(is.na(Xp), arr.ind=TRUE)
if (nrow(nai)) Xp[nai] <- cmn[nai[,2]]
Xp <- Xp[, apply(Xp,2,var)>0, drop=FALSE]
pc <- prcomp(Xp, center=TRUE, scale.=FALSE)
pci <- as.data.frame(pc$x[, seq_len(N_PC), drop=FALSE]); names(pci) <- paste0("PC", seq_len(N_PC))
Y <- Xp_cc[, apply(Xp_cc,2,function(v) var(v)>0), drop=FALSE]
bim <- dp$bim[match(colnames(Y), dp$bim$id), c("chr","pos")]
ord <- order(bim$chr, bim$pos); kt <- logical(nrow(bim)); lc <- NA; lp <- -Inf
for (k in ord) if (!identical(bim$chr[k], lc) || bim$pos[k]-lp >= THIN_BP) {
  kt[k] <- TRUE; lc <- bim$chr[k]; lp <- bim$pos[k] }
Y <- Y[, kt, drop=FALSE]
if (ncol(Y) != length(gea$rda_loci)) stop("rebuilt RDA locus set does not match the saved one")
### Zi is already centered and scaled, so it is the predictor table as it stands
ei <- as.data.frame(Zi)
cat(sprintf("inputs: %d individuals, %d loci, %d localities\n", nrow(Y), ncol(Y), NL))

### the patch, as assisted_migration_source_combinations.R finds it
r <- rast(REFUGIA); b <- classify(r, cbind(0, NA)); b[b != 1] <- NA
ptc <- patches(b, directions=8, zeroAsNA=TRUE); fr <- freq(ptc); fr <- fr[fr$count >= MINCELL, ]
kp <- ptc; kp[kp != fr$value[which.max(fr$count)]] <- NA
xy <- as.data.frame(kp, xy=TRUE, na.rm=TRUE)
pv <- terra::project(vect(xy[,c("x","y")], geom=c("x","y"), crs=crs(r)), crs(present))
Zpatch <- sapply(names(SCEN), function(S)
  colMeans(scale(terra::extract(build_future(SCEN[[S]]), pv)[, -1], center=ctr, scale=sdv), na.rm=TRUE))
cat(sprintf("patch: %d cells\n", nrow(xy)))

### the offset, and the combination search

### combination index matrices, built once
C2 <- combn(NL, 2); C3 <- combn(NL, 3)
### delta of each locality from the patch, climate columns only
deltas <- function(S) Zl[, CLIM, drop=FALSE] -
  matrix(Zpatch[CLIM, S], NL, length(CLIM), byrow=TRUE)
### weighted norms of a matrix of 4-axis rows
wnorm <- function(P, W) sqrt(as.numeric((P^2) %*% W))

search_one <- function(D, Bc, W) {
  P1 <- D %*% Bc
  o1 <- wnorm(P1, W)
  i1 <- which.min(o1)
  P2 <- (P1[C2[1,], , drop=FALSE] + P1[C2[2,], , drop=FALSE]) / 2
  o2 <- wnorm(P2, W); j2 <- which.min(o2)
  P3 <- (P1[C3[1,], , drop=FALSE] + P1[C3[2,], , drop=FALSE] + P1[C3[3,], , drop=FALSE]) / 3
  o3 <- wnorm(P3, W); j3 <- which.min(o3)
  list(best1=o1[i1], who1=LOCS[i1], o1=o1,
       best2=o2[j2], who2=LOCS[C2[, j2]],
       best3=o3[j3], who3=LOCS[C3[, j3]],
       red2=100*(o1[i1]-o2[j2])/o1[i1], red3=100*(o1[i1]-o3[j3])/o1[i1])
}
coefW <- function(fit) {
  B <- coef(fit)
  W <- summary(fit)$cont$importance[2, seq_len(NAX)]
  list(B=B[intersect(rownames(B), CLIM), seq_len(NAX), drop=FALSE], W=as.numeric(W/sum(W)))
}

### 1. observed fits, and the checks against the saved results

fit_obs <- list(
  unconditioned = rda(Y ~ ., data = ei),
  conditioned_PC1_3 = rda(as.formula(paste("Y ~", paste(names(ei), collapse=" + "),
      "+ Condition(", paste(names(pci), collapse=" + "), ")")), data = cbind(ei, pci)))
cw_obs <- lapply(fit_obs, coefW)
obs <- list()
for (M in MODS) for (S in names(SCEN))
  obs[[paste(M,S)]] <- search_one(deltas(S), cw_obs[[M]]$B, cw_obs[[M]]$W)

### The search is repeated from assisted_migration_source_combinations.R so
### that the null is evaluated with the observed machinery. It must return the
### same best combination of each size as that script saved.
mixt <- read.csv(file.path(SOURCE_DIR, "source_combinations.csv"), stringsAsFactors = FALSE)
cat("\nCheck: the search reproduces the saved combinations\n")
bad <- 0
for (M in MODS) for (S in names(SCEN)) {
  o <- obs[[paste(M,S)]]
  g <- mixt[mixt$model == M & mixt$scenario == S, ]
  if (!nrow(g)) stop("no saved mixtures for ", M, " ", S)
  for (k in 1:3) {
    if (k == 1) { want <- unique(g$best_single_offset); wr <- 0 } else {
      h <- g[g$n_localities == k, ]
      if (!nrow(h)) stop("no saved size-", k, " mixture for ", M, " ", S)
      j <- which.min(h$offset); want <- h$offset[j]; wr <- h$improvement_pct[j]
    }
    if (length(want) != 1) stop("the saved size-", k, " offset is not unique for ", M, " ", S)
    got <- c(o$best1, o$best2, o$best3)[k]
    gr  <- c(0, o$red2, o$red3)[k]
    ok <- abs(got-want) <= 1e-9 && abs(gr-wr) <= 1e-6
    if (!ok) { bad <- bad + 1
      cat(sprintf("  MISMATCH %s %s size %d: offset %.9f vs %.9f, reduction %.6f vs %.6f\n",
                  M, TAG[[S]], k, got, want, gr, wr)) }
  }
}
if (bad) stop(bad, " saved values do not reproduce; nothing written")
cat("  every offset and reduction reproduces exactly\n")

### The observed reductions against the published Table S12. Only the observed
### column is compared; the null columns depend on the null construction.
cat("\nCheck: the observed reductions reproduce Table S12\n")
if (!file.exists(S12_CSV)) stop("missing ", S12_CSV)
s12 <- read.csv(S12_CSV, stringsAsFactors = FALSE)
bad <- 0
for (M in MODS) for (S in names(SCEN)) for (k in 2:3) {
  w <- s12[s12$model == M & s12$scenario == TAG[[S]] & s12$combination_size == k, ]
  if (nrow(w) != 1) stop("Table S12 has no single row for ", M, " ", TAG[[S]], " size ", k)
  got <- if (k == 2) obs[[paste(M, S)]]$red2 else obs[[paste(M, S)]]$red3
  if (abs(got - w$observed_reduction_pct) > 1e-6) { bad <- bad + 1
    cat(sprintf("  MISMATCH %s %s size %d: %.6f vs %.6f\n", M, TAG[[S]], k, got,
                w$observed_reduction_pct)) }
}
if (bad) stop(bad, " observed reductions do not reproduce Table S12; nothing written")
cat("  all 12 observed reductions reproduce Table S12\n")

### 2. climate-only analogue: standardized Euclidean over the five climate variables

clim_only <- list()
for (S in names(SCEN)) {
  D <- deltas(S)
  e1 <- sqrt(rowSums(D^2)); i1 <- which.min(e1)
  E2 <- (D[C2[1,],,drop=FALSE] + D[C2[2,],,drop=FALSE])/2
  e2 <- sqrt(rowSums(E2^2)); j2 <- which.min(e2)
  E3 <- (D[C3[1,],,drop=FALSE] + D[C3[2,],,drop=FALSE] + D[C3[3,],,drop=FALSE])/3
  e3 <- sqrt(rowSums(E3^2)); j3 <- which.min(e3)
  clim_only[[S]] <- list(best1=e1[i1], who1=LOCS[i1], best2=e2[j2], who2=LOCS[C2[,j2]],
                         best3=e3[j3], who3=LOCS[C3[,j3]],
                         red2=100*(e1[i1]-e2[j2])/e1[i1], red3=100*(e1[i1]-e3[j3])/e1[i1])
}

### 3. diagnostics on the observed fits

hull <- list(); founder <- list()
for (M in MODS) for (S in names(SCEN)) {
  Bc <- cw_obs[[M]]$B; W <- cw_obs[[M]]$W; sw <- sqrt(W)
  ### source positions and target, in the weighted space where Euclidean = offset
  Vs <- sweep(Zl[, CLIM, drop=FALSE] %*% Bc, 2, sw, "*")   # 25 x 4
  tt <- as.numeric(sweep(matrix(Zpatch[CLIM,S], 1) %*% Bc, 2, sw, "*"))
  A <- t(Vs)                                              # 4 x 25
  Dm <- 2 * (t(A) %*% A); Dm <- Dm + diag(1e-8, NL)
  dv <- 2 * as.numeric(t(A) %*% tt)
  Am <- cbind(rep(1, NL), diag(NL))
  sol <- solve.QP(Dmat=Dm, dvec=dv, Amat=Am, bvec=c(1, rep(0, NL)), meq=1)
  l <- pmax(sol$solution, 0); l <- l/sum(l)
  dist_hull <- sqrt(sum((as.numeric(t(A %*% l)) - tt)^2))
  o <- obs[[paste(M,S)]]
  hull[[length(hull)+1]] <- data.frame(model=M, scenario=TAG[[S]],
    distance_target_to_hull=dist_hull, best_single_offset=o$best1,
    ratio=dist_hull/o$best1, inside_hull=dist_hull < 1e-8,
    n_localities_with_weight=sum(l > 1e-6), stringsAsFactors=FALSE)
  ### founder-level offset for each best combination
  for (k in 2:3) {
    who <- if (k == 2) o$who2 else o$who3
    di <- o$o1[match(who, LOCS)]
    founder[[length(founder)+1]] <- data.frame(model=M, scenario=TAG[[S]],
      combination_size=k, localities=paste(who, collapse="+"),
      centroid_offset=if (k==2) o$best2 else o$best3,
      founder_level_offset=sqrt(mean(di^2)),
      member_offsets=paste(sprintf("%.4f", di), collapse=";"), stringsAsFactors=FALSE)
  }
}
HULL <- do.call(rbind, hull); FOUND <- do.call(rbind, founder)

### 4. the permuted environments, and the identity check
fm_cond <- as.formula(paste("Y ~", paste(names(ei), collapse=" + "),
                            "+ Condition(", paste(names(pci), collapse=" + "), ")"))
### Each individual takes the standardized environment of the locality its own
### locality is mapped to, in the units of the observed fit, with no
### restandardization.
permuted_env <- function(map) {
  e <- as.data.frame(Zl[map[loc], , drop = FALSE])
  names(e) <- names(ei); rownames(e) <- rownames(ei)
  e
}
refit_reductions <- function(eip) {
  fp <- list(unconditioned = rda(Y ~ ., data = eip),
             conditioned_PC1_3 = rda(fm_cond, data = cbind(eip, pci)))
  out <- list()
  for (M in MODS) {
    cw <- coefW(fp[[M]])
    for (S in names(SCEN)) out[[paste(M, S)]] <- search_one(deltas(S), cw$B, cw$W)
  }
  out
}

cat("\nCheck: the identity permutation reproduces the observed reductions\n")
id_env <- permuted_env(setNames(LOCS, LOCS))
cat(sprintf("  largest difference between the identity environments and the observed ones: %.3g\n",
            max(abs(as.matrix(id_env) - as.matrix(ei)))))
idr <- refit_reductions(id_env)
IDPERM <- do.call(rbind, lapply(MODS, function(M) do.call(rbind, lapply(names(SCEN), function(S)
  data.frame(model = M, scenario = TAG[[S]], combination_size = 2:3,
             observed = c(obs[[paste(M, S)]]$red2, obs[[paste(M, S)]]$red3),
             identity = c(idr[[paste(M, S)]]$red2, idr[[paste(M, S)]]$red3))))))
IDPERM$difference <- IDPERM$identity - IDPERM$observed
cat(sprintf("  largest absolute difference in reduction: %.3g percentage points\n", max(abs(IDPERM$difference))))
if (max(abs(IDPERM$difference)) > 1e-8) {
  print(IDPERM, row.names = FALSE)
  stop("the identity permutation does not reproduce the observed reductions; nothing written")
}

### 5. the permutation null
cat(sprintf("\n%d permutations, seed %d\n", NPERM, SEED))
null <- array(NA_real_, dim=c(NPERM, length(MODS), length(SCEN), 2),
              dimnames=list(NULL, MODS, names(SCEN), c("red2","red3")))
t0 <- Sys.time()
for (p in seq_len(NPERM)) {
  set.seed(SEED + p)
  pm <- sample(NL)                      # permute environments among localities
  map <- setNames(LOCS[pm], LOCS)       # locality -> locality whose environment it takes
  s <- refit_reductions(permuted_env(map))
  for (M in MODS) for (S in names(SCEN)) {
    null[p, M, S, "red2"] <- s[[paste(M, S)]]$red2
    null[p, M, S, "red3"] <- s[[paste(M, S)]]$red3
  }
  if (p %% 100 == 0) cat(sprintf("  %d of %d, %.1f min elapsed\n", p, NPERM,
      as.numeric(difftime(Sys.time(), t0, units="mins"))))
}

### 6. assemble and write

rows <- list()
for (M in MODS) for (S in names(SCEN)) for (k in 2:3) {
  o <- obs[[paste(M,S)]]
  ov <- if (k == 2) o$red2 else o$red3
  nv <- null[, M, S, if (k == 2) "red2" else "red3"]
  rows[[length(rows)+1]] <- data.frame(
    model=M, scenario=TAG[[S]], combination_size=k,
    observed_reduction_pct=ov, null_mean_pct=mean(nv),
    null_lower95=unname(quantile(nv, 0.025)), null_upper95=unname(quantile(nv, 0.975)),
    p_one_tailed=(1 + sum(nv >= ov))/(NPERM + 1), permutations=NPERM,
    climate_only_reduction_pct=if (k == 2) clim_only[[S]]$red2 else clim_only[[S]]$red3,
    stringsAsFactors=FALSE)
}
NULLTAB <- do.call(rbind, rows)
CLIMTAB <- do.call(rbind, lapply(names(SCEN), function(S) data.frame(
  scenario=TAG[[S]], metric="standardized Euclidean, five climate variables",
  best_single=clim_only[[S]]$who1, offset_single=clim_only[[S]]$best1,
  best_pair=paste(clim_only[[S]]$who2, collapse="+"), offset_pair=clim_only[[S]]$best2,
  reduction_pair_pct=clim_only[[S]]$red2,
  best_triple=paste(clim_only[[S]]$who3, collapse="+"), offset_triple=clim_only[[S]]$best3,
  reduction_triple_pct=clim_only[[S]]$red3, stringsAsFactors=FALSE)))

### The combinations table. One row per scenario, model, and combination
### size, carrying the offset and the reduction from the search together with
### the null distribution and the founder-level offset. Size 1 is a single
### source, which has no mixture and therefore no null and no founder-level
### value.
crows <- list()
for (M in MODS) for (S in names(SCEN)) for (k in 1:3) {
  o <- obs[[paste(M,S)]]
  n <- NULLTAB[NULLTAB$model == M & NULLTAB$scenario == TAG[[S]] &
               NULLTAB$combination_size == k, ]
  f <- FOUND[FOUND$model == M & FOUND$scenario == TAG[[S]] &
             FOUND$combination_size == k, ]
  if (k > 1 && (nrow(n) != 1 || nrow(f) != 1))
    stop("size ", k, " for ", M, " ", TAG[[S]], " has no single null or founder row")
  crows[[length(crows)+1]] <- data.frame(
    scenario = TAG[[S]], model = M, combination_size = k,
    localities = paste(switch(k, o$who1, o$who2, o$who3), collapse="+"),
    offset = c(o$best1, o$best2, o$best3)[k],
    percent_reduction_vs_best_single = c(0, o$red2, o$red3)[k],
    null_mean      = if (k > 1) n$null_mean_pct   else NA_real_,
    null_lo        = if (k > 1) n$null_lower95    else NA_real_,
    null_hi        = if (k > 1) n$null_upper95    else NA_real_,
    p_value        = if (k > 1) n$p_one_tailed    else NA_real_,
    founder_offset = if (k > 1) f$founder_level_offset else NA_real_,
    stringsAsFactors = FALSE)
}
COMB <- do.call(rbind, crows)
write.csv(COMB, file.path(OUT, "source_mixing_combinations.csv"), row.names=FALSE)
write.csv(NULLTAB, file.path(OUT, "source_mixing_null_test.csv"), row.names=FALSE)
write.csv(CLIMTAB, file.path(OUT, "source_mixing_climate_only.csv"), row.names=FALSE)
write.csv(HULL,    file.path(OUT, "source_target_hull.csv"), row.names=FALSE)
write.csv(FOUND,   file.path(OUT, "source_founder_level_offset.csv"), row.names=FALSE)
saveRDS(null, file.path(OUT, "source_mixing_null_draws.rds"))
write.csv(IDPERM,  file.path(OUT, "source_mixing_identity_permutation.csv"), row.names=FALSE)

cat("\nNull test\n")
cat(sprintf("%-18s %-7s %4s %9s %9s %18s %8s %9s\n",
            "model","scen","size","observed","null mean","null 95%","p","clim-only"))
for (i in seq_len(nrow(NULLTAB))) with(NULLTAB[i,],
  cat(sprintf("%-18s %-7s %4d %8.2f%% %8.2f%% %8.2f to %-7.2f %8.4f %8.2f%%\n",
      model, scenario, combination_size, observed_reduction_pct, null_mean_pct,
      null_lower95, null_upper95, p_one_tailed, climate_only_reduction_pct)))
cat("\nTarget against the hull of the 25 sources\n")
for (i in seq_len(nrow(HULL))) with(HULL[i,],
  cat(sprintf("  %-18s %-7s distance %.4f, best single %.4f, ratio %.3f, inside %s, %d localities weighted\n",
      model, scenario, distance_target_to_hull, best_single_offset, ratio, inside_hull,
      n_localities_with_weight)))
cat("\nFounder-level against centroid offset\n")
for (i in seq_len(nrow(FOUND))) with(FOUND[i,],
  cat(sprintf("  %-18s %-7s %d %-14s centroid %.4f  founder %.4f\n",
      model, scenario, combination_size, localities, centroid_offset, founder_level_offset)))
cat("\nWrote", OUT, "\n")
