# Species distribution and connectivity modeling

These scripts fit the distribution models for the host plants and for Quino,
build resistance surfaces from the Quino model, and compute pairwise
resistance distances with Circuitscape. Kentaro Matsunaga wrote them. The two
R scripts combine his original scripts without changes to the analysis logic.

## Order

1. `species_distribution_models.R` has three sections: the shared settings and
   functions; the models for the five larval host plants, combined into one
   host-plant layer by taking the per-cell maximum; and the random forests for
   Quino, with and without the host-plant layer, projected to the present, the
   1901-1930 hindcast, and three future scenarios.
2. `Rscript circuitscape/circuitscape_resistance.R surfaces` builds the twelve
   resistance surfaces (two transforms of suitability at six smoothing radii)
   and the flat surface, and writes one Circuitscape INI file for each.
3. `julia circuitscape/circuitscape_pairwise_resistance.jl $QUINO_SDM/circuitscape/buffer_20km`
   runs Circuitscape.jl on every INI file.
4. `Rscript circuitscape/circuitscape_resistance.R matrices` collects the
   results into pairwise matrices for localities and individuals.
   `local_r_scripts/mlpe_landscape_models.R` does not read these matrices: it
   reads the Circuitscape `*_resistances_3columns.out` files and
   `site_nodes.csv` directly.

## Setup

Both scripts read every data location relative to one folder:

```
export QUINO_SDM=/path/to/project   # default: the current directory
export CS_BUFFER_KM=20              # buffer around the localities in km, the same for both Circuitscape stages
```

`species_distribution_models.R` expects `predictors/` and `climateNA/` (the
present and future ClimateNA layers), the vascular-plant occurrence table at
`tracheophyta_NA/tracheophyta_north_america.csv`, and the 1901-1930 normal
under `climateNAlayers/ClimateNA/`, all under `$QUINO_SDM`. Outputs go under
`$QUINO_SDM/results/`.

`circuitscape/circuitscape_resistance.R` reads the present-day Quino suitability from
`$QUINO_SDM/results/predictions/full_host_random_present.tif` and the
localities from `$QUINO_SDM/circuitscape/data/quino_localities_for_SDM.csv`,
and writes each buffer to its own folder, `$QUINO_SDM/circuitscape/buffer_<km>km/`.

## Not yet included

`quino_shape.R`, which computes the MESS and SHAPE novelty surfaces after the Quino models.

## Not included

The occurrence records are not included. They locate a federally endangered
species, and most are third-party records (GBIF and U.S. Fish and Wildlife
Service surveys). The ClimateNA, soil, and terrain layers are also not
included; they are licensed separately.
