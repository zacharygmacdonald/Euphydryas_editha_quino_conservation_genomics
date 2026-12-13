# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# genomic_offset_elevation_and_climate.R. Whether the per-locality genomic
# offset tracks elevation, county, or the magnitude of projected climate
# change, with permutation p-values, and elevation's association once that
# magnitude is controlled for. Also how strongly the genotype principal
# components the conditioned RDA uses track elevation and county.
#
# Inputs:  $OUT_DIR/GEA/environment_extracted.csv and $OUT_DIR/GEA/quino_gea.rds
#          (from gea_rda_lfmm.sh); $OUT_DIR/offset/offset_by_locality.csv (from
#          genomic_offset_future_climate.R); <repo>/inputs/locality_elevations.tsv;
#          <repo>/inputs/pop_county.txt; $METADATA;
#          $CLIMATE_DIR/climatena_300m_reduced.tif and
#          $CLIMATE_DIR/ssp245_2071-2100.tif, ssp370_2071-2100.tif, and
#          ssp585_2071-2100.tif
# Outputs: $OUT_DIR/supplementary/genomic_offset_elevation_and_climate.tsv and
#          $OUT_DIR/supplementary/gea_pc_confounding.tsv
# Usage:   Rscript genomic_offset_elevation_and_climate.R   (NPERM=20000 by default)

### The offset is the distance between where an individual's genotype sits in
### the constrained ordination now and where the same genotype would sit under
### future climate. It therefore has two ingredients: how much the environment
### moves, and how strongly the genotypes respond to it. If the first
### dominates, the offset mainly measures climate exposure. This script
### measures how much of the offset follows the magnitude of climate change at
### each locality, and how the offset relates to elevation and county.
###
### Permutation p-values count the observed statistic as one of the
### permutations: (number at least as extreme + 1) / (NPERM + 1).

suppressPackageStartupMessages(library(terra))
script_dir <- function() {
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else getwd()
}
REPO        <- script_dir()
DATA_DIR    <- Sys.getenv("DATA_DIR", file.path(REPO, "data"))
OUT_DIR     <- Sys.getenv("OUT_DIR",  file.path(REPO, "results"))
METADATA    <- Sys.getenv("METADATA", file.path(DATA_DIR, "sample_metadata.csv"))
CLIMATE_DIR <- Sys.getenv("CLIMATE_DIR", file.path(DATA_DIR, "climate"))
OUT <- file.path(OUT_DIR, "supplementary")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
NPERM <- as.integer(Sys.getenv("NPERM", "20000"))

USE <- c(continentality="Normal_1991_2020_TD", temp_winter="Normal_1991_2020_Tave_wt",
         temp_summer="Normal_1991_2020_Tave_sm", precip_winter="Normal_1991_2020_PPT_wt",
         precip_summer="Normal_1991_2020_PPT_sm", EVI_median="EVI", heatload="heatload_unmasked")
CM <- c(continentality="TD", temp_winter="Tave_wt", temp_summer="Tave_sm",
        precip_winter="PPT_wt", precip_summer="PPT_sm")

env <- read.csv(file.path(OUT_DIR, "GEA/environment_extracted.csv"))
loc <- env[!duplicated(env$location_ID), ]
off <- read.csv(file.path(OUT_DIR, "offset/offset_by_locality.csv"))
off <- off[match(loc$location_ID, off$location_ID), ]
el  <- read.delim(file.path(REPO, "inputs", "locality_elevations.tsv"),
                  header = FALSE, col.names = c("loc", "e"))
elev <- el$e[match(loc$location_ID, el$loc)]
cty <- read.delim(file.path(REPO, "inputs", "pop_county.txt"),
                  header = FALSE, col.names = c("s", "c"))
m <- env[match(cty$s, env$sample), ]
loc_county <- tapply(as.character(cty$c), m$location_ID, function(x) x[1])
county <- as.numeric(loc_county[loc$location_ID] == "Riverside")

pres <- rast(file.path(CLIMATE_DIR, "climatena_300m_reduced.tif"))[[USE]]
names(pres) <- names(USE)
pts <- terra::project(vect(loc, geom = c("lon","lat"), crs = "EPSG:4326"), crs(pres))
allp <- terra::project(vect(env, geom = c("lon","lat"), crs = "EPSG:4326"), crs(pres))
nowall <- terra::extract(pres, allp)[, -1]
ctr <- colMeans(nowall); sdv <- apply(nowall, 2, sd)
now <- terra::extract(pres, pts)[, -1]

perm_p <- function(x, y) {
  set.seed(1); obs <- abs(cor(x, y))
  (sum(replicate(NPERM, abs(cor(x, sample(y))) >= obs)) + 1) / (NPERM + 1)
}

res <- NULL
for (S in c("ssp245","ssp370","ssp585")) {
  p <- rast(file.path(CLIMATE_DIR, sprintf("%s_2071-2100.tif", S)))[[CM]]; names(p) <- names(CM)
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
write.table(res, file.path(OUT, "genomic_offset_elevation_and_climate.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

### How much of the elevation pattern the genotype PCs used by the conditioned
### model capture
g <- readRDS(file.path(OUT_DIR, "GEA/quino_gea.rds"))
pcs <- as.matrix(g$pcs)
meta <- read.csv(METADATA, stringsAsFactors = FALSE)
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
cat("\nWrote", file.path(OUT, "genomic_offset_elevation_and_climate.tsv"), "and", file.path(OUT, "gea_pc_confounding.tsv"), "\n")
