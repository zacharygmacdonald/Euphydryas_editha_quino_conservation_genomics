### Author: Zachary G. MacDonald (zmacdona@ucr.edu)
### Claude (Anthropic) was used to standardize and format this script.

### ============================================================
###  offset_elevation_and_climate_checks.R. Is the genomic offset telling us about genetics, or about
### how much the climate changes at each site?
### WHY. The offset is the distance between where an individual's genotype
### sits in the constrained ordination now and where the same genotype would
### sit under future climate. It therefore has two ingredients: how much the
### environment moves, and how strongly the genotypes respond to it. If the
### first dominates, the offset is a map of climate exposure wearing genetic
### clothing, and should not be read as a statement about adaptation. This
### measures both, and how the result relates to elevation and county.
### Usage: Rscript offset_elevation_and_climate_checks.R [OUTDIR]
### ============================================================

suppressPackageStartupMessages(library(terra))
BASE <- Sys.getenv("BASE", "..")
INPUTS <- Sys.getenv("INPUTS", "inputs")
args <- commandArgs(trailingOnly = TRUE)
OUT  <- if (length(args) >= 1) args[1] else file.path(BASE, "outputs/checks")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
SD <- Sys.getenv("SDM_DIR", Sys.getenv("SDM_DIR", "../sdm"))
NPERM <- as.integer(Sys.getenv("NPERM", "20000"))

USE <- c(continentality="Normal_1991_2020_TD", temp_winter="Normal_1991_2020_Tave_wt",
         temp_summer="Normal_1991_2020_Tave_sm", precip_winter="Normal_1991_2020_PPT_wt",
         precip_summer="Normal_1991_2020_PPT_sm", EVI_median="EVI", heatload="heatload_unmasked")
CM <- c(continentality="TD", temp_winter="Tave_wt", temp_summer="Tave_sm",
        precip_winter="PPT_wt", precip_summer="PPT_sm")

env <- read.csv(file.path(BASE, "outputs/GEA/environment_extracted.csv"))
loc <- env[!duplicated(env$location_ID), ]
off <- read.csv(file.path(BASE, "outputs/offset/offset_by_locality.csv"))
off <- off[match(loc$location_ID, off$location_ID), ]
el  <- read.delim(file.path(INPUTS, "locality_elevations.tsv"),
                  header = FALSE, col.names = c("loc", "e"))
elev <- el$e[match(loc$location_ID, el$loc)]
cty <- read.delim(file.path(BASE, "outputs/pops/pop_county.txt"),
                  header = FALSE, col.names = c("s", "c"))
m <- env[match(cty$s, env$sample), ]
loc_county <- tapply(as.character(cty$c), m$location_ID, function(x) x[1])
county <- as.numeric(loc_county[loc$location_ID] == "Riverside")

pres <- rast(file.path(SD, "ccgp/predictors/final_predictors/climatena_300m_reduced.tif"))[[USE]]
names(pres) <- names(USE)
pts <- terra::project(vect(loc, geom = c("lon","lat"), crs = "EPSG:4326"), crs(pres))
allp <- terra::project(vect(env, geom = c("lon","lat"), crs = "EPSG:4326"), crs(pres))
nowall <- terra::extract(pres, allp)[, -1]
ctr <- colMeans(nowall); sdv <- apply(nowall, 2, sd)
now <- terra::extract(pres, pts)[, -1]

perm_p <- function(x, y) {
  set.seed(1); obs <- abs(cor(x, y))
  mean(replicate(NPERM, abs(cor(x, sample(y))) >= obs))
}

res <- NULL
for (S in c("ssp245","ssp370","ssp585")) {
  p <- rast(file.path(SD, sprintf("climatena_data/%s_2071-2100.tif", S)))[[CM]]; names(p) <- names(CM)
  fut <- c(p, pres[[setdiff(names(USE), names(CM))]])[[names(USE)]]
  then <- terra::extract(fut, pts)[, -1]
  dz <- sweep(sweep(then, 2, ctr), 2, sdv, "/") - sweep(sweep(now, 2, ctr), 2, sdv, "/")
  mag <- sqrt(rowSums(dz^2))
  o <- off[[paste0("offset_", S)]]
  res <- rbind(res, data.frame(scenario = S,
    min = min(o), max = max(o),
    r_elevation = cor(o, elev), p_elevation = perm_p(o, elev),
    r_county = cor(o, county), p_county = perm_p(o, county),
    r_climate_change = cor(o, mag),
    r_climate_change_vs_elevation = cor(mag, elev),
    r_elevation_given_climate_change = cor(resid(lm(o ~ mag)), resid(lm(elev ~ mag)))))
  cat(sprintf("%s: offset %.3f to %.3f | elevation r=%+.3f p=%.4f | county r=%+.3f | climate-change r=%+.3f | elevation given change r=%+.3f\n",
      S, min(o), max(o), cor(o, elev), perm_p(o, elev), cor(o, county), cor(o, mag),
      cor(resid(lm(o ~ mag)), resid(lm(elev ~ mag)))))
}
write.table(res, file.path(OUT, "offset_checks.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

### how much of the elevation pattern in the conditioning is structure
g <- readRDS(file.path(BASE, "outputs/GEA/quino_gea.rds"))
pcs <- as.matrix(g$pcs)
meta <- read.csv(file.path(BASE, "Euphydryas_metadata_vcf_order.csv"), stringsAsFactors = FALSE)
meta$sample <- trimws(meta$sample); mm <- meta[match(g$samples, meta$sample), ]
ei <- el$e[match(trimws(mm$location_ID), el$loc)]
cc <- cty$c[match(g$samples, cty$s)]
pcres <- data.frame(component = colnames(pcs),
                    r_elevation = apply(pcs, 2, function(v) cor(v, ei)),
                    r_county = apply(pcs, 2, function(v) cor(v, as.numeric(cc == "Riverside"))))
r2 <- summary(lm(ei ~ pcs))$r.squared
cat(sprintf("\ngenotype PCs conditioned on: elevation r = %s\n",
            paste(sprintf("%+.3f", pcres$r_elevation), collapse = ", ")))
cat(sprintf("the PCs together explain %.3f of the variance in elevation\n", r2))
cat(sprintf("elevation against county: r = %+.3f\n", cor(ei, as.numeric(cc == "Riverside"))))
pcres <- rbind(pcres, data.frame(component = "all_PCs_R2_on_elevation",
                                 r_elevation = r2, r_county = NA))
write.table(pcres, file.path(OUT, "gea_pc_confounding.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nWrote", file.path(OUT, "offset_checks.tsv"), "and", file.path(OUT, "gea_pc_confounding.tsv"), "\n")
