###  assisted_migration_tables.R. The two assisted-migration supplement tables, assembled from
### the saved donor-matching outputs of.
### NOTHING IS RERUN, REFITTED OR RECOMPUTED. Every offset, climate distance,
### mixture and improvement is copied from
### outputs/v2/donor_matching/donor_locality_rankings.csv and
### donor_mixtures.csv exactly as saved.
### TWO COLUMNS COME FROM OUTSIDE donor_matching, because they are not in it:
### county and elevation_m. Both are taken, again as saved, from
### offset_corrected/locality_pair_offsets.csv, which carries them per locality from
### the latitude 33.0 county cut and from inputs/locality_elevations.tsv.
### They are not recomputed here.
### THE SAVED MIXTURES ARE THE TOP TEN per scenario and model, pairs and
### triples together. Every one of the six scenario-model combinations happens
### to contain at least one pair and one triple, so the best of each size is
### present in the saved output and nothing has to be enumerated again. The
### script checks that rather than assuming it, and stops if any combination is
### missing a size.
### VERIFICATION. The Spearman correlations quoted in the Results are
### recomputed from table 1's own columns and checked against both the saved
### donor_ranking_robustness.csv and the quoted values, and the triple
### improvement range is checked against 14.2 to 55.5 per cent. The script
### writes nothing if any check fails.
### Usage: Rscript assisted_migration_tables.R DONOR_DIR
BASE <- Sys.getenv("BASE", "..")
args <- commandArgs(trailingOnly = TRUE)
DIR  <- if (length(args) >= 1) args[1] else file.path(BASE, "outputs/v2/donor_matching")
SCEN <- c("ssp245", "ssp370", "ssp585")
MODS <- c("conditioned_PC1_3", "unconditioned")
TAG  <- c(ssp245 = "SSP245", ssp370 = "SSP370", ssp585 = "SSP585")

rk  <- read.csv(file.path(DIR, "donor_locality_rankings.csv"), stringsAsFactors = FALSE)
mx  <- read.csv(file.path(DIR, "donor_mixtures.csv"), stringsAsFactors = FALSE)
rb  <- read.csv(file.path(DIR, "donor_ranking_robustness.csv"), stringsAsFactors = FALSE)
ce  <- read.csv(file.path(BASE, "outputs/v2/offset_corrected/locality_pair_offsets.csv"),
                stringsAsFactors = FALSE)
stopifnot(all(rk$version == "climate_only"))
LOCS <- sort(unique(rk$locality))
cat(sprintf("%d localities, %d ranking rows, %d mixture rows\n",
            length(LOCS), nrow(rk), nrow(mx)))

### county and elevation, per locality, from the saved pair table
cty <- c(); elv <- c()
for (i in seq_len(nrow(ce))) {
  cty[ce$loc1[i]] <- ce$county1[i]; cty[ce$loc2[i]] <- ce$county2[i]
  elv[ce$loc1[i]] <- ce$elev1[i];   elv[ce$loc2[i]] <- ce$elev2[i]
}
if (!all(LOCS %in% names(cty))) stop("county missing for some localities")

### the climate distance does not depend on the model; confirm before using one
for (S in SCEN) {
  a <- rk$env_distance[rk$scenario == S & rk$model == MODS[1]][order(rk$locality[rk$scenario == S & rk$model == MODS[1]])]
  b <- rk$env_distance[rk$scenario == S & rk$model == MODS[2]][order(rk$locality[rk$scenario == S & rk$model == MODS[2]])]
  if (max(abs(a - b)) > 1e-12) stop("env_distance differs between models for ", S)
}
cat("climate distance identical across models, as it must be\n")

get <- function(S, M, col) {
  g <- rk[rk$scenario == S & rk$model == M, ]
  g[[col]][match(LOCS, g$locality)]
}

T1 <- data.frame(locality = LOCS, county = unname(cty[LOCS]),
                 elevation_m = unname(elv[LOCS]), stringsAsFactors = FALSE)
for (M in MODS) for (S in SCEN)
  T1[[paste0(if (M == MODS[1]) "cond_" else "uncond_", TAG[[S]])]] <- get(S, M, "offset")
for (S in SCEN) T1[[paste0("climdist_", TAG[[S]])]] <- get(S, MODS[1], "env_distance")

### verification, before anything is written

bad <- 0
chk <- function(lbl, got, want, tol) {
  ok <- abs(got - want) <= tol
  cat(sprintf("  %-46s got %.4f  expected %.4f  %s\n", lbl, got, want,
              if (ok) "ok" else "MISMATCH"))
  if (!ok) bad <<- bad + 1
}
sp <- function(a, b) cor(a, b, method = "spearman")
cat("\nSpearman correlations recomputed from table 1:\n")
### against the saved robustness file, every row of it
for (i in seq_len(nrow(rb))) {
  t <- rb$test[i]; cm <- rb$comparison[i]; M <- rb$model[i]
  if (t == "4a scenario pair") {
    s <- regmatches(cm, gregexpr("ssp[0-9]+", cm))[[1]]
    pre <- if (M == MODS[1]) "cond_" else "uncond_"
    got <- sp(T1[[paste0(pre, TAG[[s[1]]])]], T1[[paste0(pre, TAG[[s[2]]])]])
  } else if (t == "4b model pair") {
    s <- regmatches(cm, regexpr("ssp[0-9]+", cm))
    got <- sp(T1[[paste0("cond_", TAG[[s]])]], T1[[paste0("uncond_", TAG[[s]])]])
  } else {
    s <- cm; pre <- if (M == MODS[1]) "cond_" else "uncond_"
    got <- sp(T1[[paste0(pre, TAG[[s]])]], T1[[paste0("climdist_", TAG[[s]])]])
  }
  chk(sprintf("%s | %s | %s", t, cm, M), got, rb$spearman_rho[i], 5e-4)
}
cat("\nagainst the values quoted in the Results:\n")
chk("conditioned SSP245 vs SSP370 = 0.902",
    sp(T1$cond_SSP245, T1$cond_SSP370), 0.902, 5e-4)
cvu <- sapply(SCEN, function(S) sp(T1[[paste0("cond_", TAG[[S]])]], T1[[paste0("uncond_", TAG[[S]])]]))
chk("conditioned vs unconditioned, minimum = 0.179", min(cvu), 0.179, 5e-4)
chk("conditioned vs unconditioned, maximum = 0.417", max(cvu), 0.417, 5e-4)
uvc <- sapply(SCEN, function(S) sp(T1[[paste0("uncond_", TAG[[S]])]], T1[[paste0("climdist_", TAG[[S]])]]))
chk("unconditioned vs climate distance, min = 0.887", min(uvc), 0.887, 5e-4)
chk("unconditioned vs climate distance, max = 0.943", max(uvc), 0.943, 5e-4)
cvc <- sapply(SCEN, function(S) sp(T1[[paste0("cond_", TAG[[S]])]], T1[[paste0("climdist_", TAG[[S]])]]))
chk("conditioned vs climate distance, min = 0.047", min(cvc), 0.047, 5e-4)
chk("conditioned vs climate distance, max = 0.543", max(cvc), 0.543, 5e-4)

### table 2

rows <- list()
for (S in SCEN) for (M in MODS) {
  g <- rk[rk$scenario == S & rk$model == M, ]
  i1 <- which.min(g$offset)
  rows[[length(rows) + 1]] <- data.frame(
    scenario = TAG[[S]], model = M, combination_size = 1L,
    localities = g$locality[i1], offset = g$offset[i1],
    percent_reduction_vs_best_single = 0, stringsAsFactors = FALSE)
  for (k in 2:3) {
    h <- mx[mx$scenario == S & mx$model == M & mx$n_localities == k, ]
    if (!nrow(h)) stop("no size-", k, " mixture saved for ", S, " ", M)
    j <- which.min(h$offset)
    rows[[length(rows) + 1]] <- data.frame(
      scenario = TAG[[S]], model = M, combination_size = k,
      localities = h$localities[j], offset = h$offset[j],
      percent_reduction_vs_best_single = h$improvement_pct[j], stringsAsFactors = FALSE)
    ### the saved best_single_offset must agree with the ranking table
    if (abs(h$best_single_offset[j] - g$offset[i1]) > 1e-9)
      stop("saved best_single_offset disagrees with the ranking table for ", S, " ", M)
  }
}
T2 <- do.call(rbind, rows)
tri <- T2$percent_reduction_vs_best_single[T2$combination_size == 3 & T2$model == MODS[1]]
cat("\ntriple improvement, conditioned model:\n")
chk("smallest triple reduction = 14.2%", min(tri), 14.2, 0.05)
chk("largest triple reduction = 55.5%",  max(tri), 55.5, 0.05)

if (bad) stop(bad, " check(s) failed; nothing written")
cat("\nall checks pass\n")

write.csv(T1, file.path(DIR, "quino_assisted_migration_localities.csv"), row.names = FALSE)
write.csv(T2, file.path(DIR, "quino_assisted_migration_combinations.csv"), row.names = FALSE)

cat(sprintf("\n=== quino_assisted_migration_localities.csv, %d rows ===\n", nrow(T1)))
T1p <- T1[order(T1$cond_SSP245), ]
cat(sprintf("%-5s %-10s %8s | %7s %7s %7s | %7s %7s %7s | %7s %7s %7s\n",
            "loc","county","elev_m","c245","c370","c585","u245","u370","u585","d245","d370","d585"))
for (i in seq_len(nrow(T1p))) with(T1p[i, ],
  cat(sprintf("%-5s %-10s %8.1f | %7.4f %7.4f %7.4f | %7.4f %7.4f %7.4f | %7.3f %7.3f %7.3f\n",
      locality, county, elevation_m, cond_SSP245, cond_SSP370, cond_SSP585,
      uncond_SSP245, uncond_SSP370, uncond_SSP585,
      climdist_SSP245, climdist_SSP370, climdist_SSP585)))
cat(sprintf("\n=== quino_assisted_migration_combinations.csv, %d rows ===\n", nrow(T2)))
cat(sprintf("%-8s %-18s %4s %-14s %8s %9s\n",
            "scenario","model","size","localities","offset","reduction"))
for (i in seq_len(nrow(T2))) with(T2[i, ],
  cat(sprintf("%-8s %-18s %4d %-14s %8.4f %8.1f%%\n",
      scenario, model, combination_size, localities, offset,
      percent_reduction_vs_best_single)))
cat("\nWrote both tables to", DIR, "\n")
