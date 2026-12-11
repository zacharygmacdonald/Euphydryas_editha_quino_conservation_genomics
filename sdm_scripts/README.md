# Species distribution and connectivity modelling

These scripts fit the distribution models for the host plants and for Quino,
build the resistance surfaces from the Quino model, and compute pairwise
resistance distances with Circuitscape. Kentaro Matsunaga wrote them; they are
kept here as he ran them, with only the file paths and script names changed to
match the rest of the repository.

## Order

1. `hostplant_distribution_models.R` fits a model for each of the five larval
   host plants and combines them into one host-plant layer by taking the
   per-cell maximum.
2. `quino_distribution_models.R` fits the random forests for Quino, with and
   without the host-plant layer, and projects them to the present, the
   1901-1930 hindcast, and three future scenarios.
3. `circuitscape/circuitscape_site_checks.R` and
   `circuitscape/circuitscape_nodata_holes.R` check the sampling localities and
   the suitability surface before any resistance surface is built.
4. `circuitscape/resistance_surfaces.R` builds the twelve resistance surfaces
   (two transforms of suitability at six smoothing radii) and the flat surface,
   and writes one Circuitscape INI file for each.
5. `circuitscape/circuitscape_pairwise_resistance.jl` runs Circuitscape.jl on
   every INI file.
6. `circuitscape/resistance_distance_matrices.R` collects the results into
   pairwise matrices for localities and individuals. These are what
   `local_r_scripts/mlpe_landscape_models.R` reads.

## Setup

Every script reads one variable:

```
export QUINO_SDM=/path/to/sdm_scripts   # the folder holding quino_common.R
```

It defaults to the current directory. The circuitscape scripts look for
`circuitscape/cs_common.R` under the same folder, and write their checks,
surfaces, INI files, Circuitscape output, and matrices under `circuitscape/`.

Shared settings and functions (file locations, predictor sets, model fitting,
projection, and the Circuitscape settings) are in `quino_common.R` and
`circuitscape/cs_common.R`.

## Still to be added

`quino_common.R`, `circuitscape/cs_common.R`, and `quino_shape.R` (the
novelty measures run after the Quino models) are not here yet, and the scripts
above do not run without the two shared files.

## Not included

The occurrence records are not included. They locate a federally endangered
species, and most are third-party records (GBIF and U.S. Fish and Wildlife
Service surveys). The ClimateNA, soil, and terrain layers are also not
included; they are licensed separately.
