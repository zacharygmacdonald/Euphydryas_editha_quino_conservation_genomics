###  supplementary_offset_table.R. The per-locality climate genomic offset table for the
### supplement.
### NOTHING IS REFITTED AND NOTHING IS RECOMPUTED THAT ALREADY EXISTS. The
### offsets are copied from the corrected outputs, variance weighted, not the
### equal-weight columns.
### THE CLIMATE-CHANGE MAGNITUDE is the one column that was never saved. Step
### offset_elevation_and_climate_checks.R computes it, uses it for three correlations, and discards it. The block
### below is offset_elevation_and_climate_checks.R's own construction, reproduced line for line from lines 30 to
### 62 of that script so that the values are the same ones its correlations
### were taken from. In particular:
###   - the standardising centre and scale come from ALL 59 individuals
###     (nowall), not from the localities;
###   - present and future are extracted AT THE LOCALITY COORDINATE, not
###     averaged over each locality's individuals, which is what offset_elevation_and_climate_checks.R does and
###     differs from how other steps build locality environments;
###   - mag <- sqrt(rowSums(dz^2)) is taken verbatim.
### The script then checks its own magnitudes against the published
### correlations in genomic_offset_checks.csv, 0.892, 0.863 and 0.964, and
### stops without writing if they do not reproduce.
### Usage: Rscript supplementary_offset_table.R OUT_FILE

suppressPackageStartupMessages(library(terra))
BASE <- Sys.getenv("BASE", "..")
INPUTS <- Sys.getenv("INPUTS", "inputs")
args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("usage: supplementary_offset_table.R OUT_FILE")
DEST <- args[1]
dir.create(dirname(DEST), recursive = TRUE, showWarnings = FALSE)
SD <- Sys.getenv("SDM_DIR", Sys.getenv("SDM_DIR", "../sdm"))

### ---- verbatim from offset_elevation_and_climate_checks.R, lines 24 to 62 ----
USE <- c(continentality="Normal_1991_2020_TD", temp_winter="Normal_1991_2020_Tave_wt",
         temp_summer="Normal_1991_2020_Tave_sm", precip_winter="Normal_1991_2020_PPT_wt",
         precip_summer="Normal_1991_2020_PPT_sm", EVI_median="EVI", heatload="heatload_unmasked")
CM <- c(continentality="TD", temp_winter="Tave_wt", temp_summer="Tave_sm",
        precip_winter="PPT_wt", precip_summer="PPT_sm")

env <- read.csv(file.path(BASE, "outputs/v2/GEA/environment_extracted.csv"))
loc <- env[!duplicated(env$location_ID), ]
off <- read.csv(file.path(BASE, "outputs/v2/offset/offset_by_locality.csv"))
off <- off[match(loc$location_ID, off$location_ID), ]
el  <- read.delim(file.path(INPUTS, "locality_elevations.tsv"),
                  header = FALSE, col.names = c("loc", "e"))
elev <- el$e[match(loc$location_ID, el$loc)]
cty <- read.delim(file.path(BASE, "outputs/v2/pops/pop_county.txt"),
                  header = FALSE, col.names = c("s", "c"))
m <- env[match(cty$s, env$sample), ]
loc_county <- tapply(as.character(cty$c), m$location_ID, function(x) x[1])

pres <- rast(file.path(SD, "ccgp/predictors/final_predictors/climatena_300m_reduced.tif"))[[USE]]
names(pres) <- names(USE)
pts <- terra::project(vect(loc, geom = c("lon","lat"), crs = "EPSG:4326"), crs(pres))
allp <- terra::project(vect(env, geom = c("lon","lat"), crs = "EPSG:4326"), crs(pres))
nowall <- terra::extract(pres, allp)[, -1]
ctr <- colMeans(nowall); sdv <- apply(nowall, 2, sd)
now <- terra::extract(pres, pts)[, -1]

MAG <- list()
for (S in c("ssp245","ssp370","ssp585")) {
  p <- rast(file.path(SD, sprintf("climatena_data/%s_2071-2100.tif", S)))[[CM]]; names(p) <- names(CM)
  fut <- c(p, pres[[setdiff(names(USE), names(CM))]])[[names(USE)]]
  then <- terra::extract(fut, pts)[, -1]
  dz <- sweep(sweep(then, 2, ctr), 2, sdv, "/") - sweep(sweep(now, 2, ctr), 2, sdv, "/")
  mag <- sqrt(rowSums(dz^2))
  MAG[[S]] <- mag
}
### ---- end of the verbatim block ----

### the published correlations this must reproduce
pub <- read.delim(file.path(BASE, "outputs/v2/checks/offset_checks.tsv"),
                  stringsAsFactors = FALSE)
cat("checking the magnitudes against the published correlations\n")
bad <- 0
for (S in c("ssp245","ssp370","ssp585")) {
  o <- off[[paste0("offset_", S)]]
  got <- cor(o, MAG[[S]])
  want <- pub$r_climate_change[pub$scenario == S]
  d <- abs(got - want)
  cat(sprintf("  %s: r = %.9f, published %.9f, difference %.3e%s\n",
              S, got, want, d, if (d <= 1e-9) "" else "   DIFFERS"))
  if (d > 1e-9) bad <- bad + 1
}
if (bad) stop(bad, " correlation(s) do not reproduce; nothing written")
cat("  all three reproduce\n")

### the offsets come from the CORRECTED file, which differs from the one offset_elevation_and_climate_checks.R
### read only in the unconditioned columns; the conditioned columns are
### identical, which is checked here
cor_off <- read.csv(file.path(BASE, "outputs/v2/offset_corrected/offset_by_locality_corrected.csv"),
                    stringsAsFactors = FALSE)
cor_off <- cor_off[match(loc$location_ID, cor_off$location_ID), ]
for (S in c("ssp245","ssp370","ssp585")) {
  d <- max(abs(cor_off[[paste0("offset_", S)]] - off[[paste0("offset_", S)]]))
  if (d > 1e-12) stop("the conditioned offsets differ between the two files for ", S)
}
cat("  conditioned offsets identical in the original and corrected files\n")

tab <- data.frame(
  locality    = loc$location_ID,
  county      = unname(loc_county[loc$location_ID]),
  elevation_m = elev,
  cond_SSP245 = cor_off$offset_ssp245,
  cond_SSP370 = cor_off$offset_ssp370,
  cond_SSP585 = cor_off$offset_ssp585,
  uncond_SSP245 = cor_off$offset_ssp245_uncond,
  uncond_SSP370 = cor_off$offset_ssp370_uncond,
  uncond_SSP585 = cor_off$offset_ssp585_uncond,
  climchange_SSP245 = MAG$ssp245,
  climchange_SSP370 = MAG$ssp370,
  climchange_SSP585 = MAG$ssp585,
  stringsAsFactors = FALSE)
tab <- tab[order(-tab$cond_SSP245), ]
write.csv(tab, DEST, row.names = FALSE)

cat(sprintf("\n%d localities\n\n", nrow(tab)))
cat(sprintf("%-5s %-10s %9s | %8s %8s %8s | %8s %8s %8s | %7s %7s %7s\n",
            "loc","county","elev_m","c245","c370","c585","u245","u370","u585","m245","m370","m585"))
for (i in seq_len(nrow(tab))) with(tab[i, ],
  cat(sprintf("%-5s %-10s %9.1f | %8.4f %8.4f %8.4f | %8.4f %8.4f %8.4f | %7.4f %7.4f %7.4f\n",
      locality, county, elevation_m, cond_SSP245, cond_SSP370, cond_SSP585,
      uncond_SSP245, uncond_SSP370, uncond_SSP585,
      climchange_SSP245, climchange_SSP370, climchange_SSP585)))
cat("\nWrote", DEST, "\n")
