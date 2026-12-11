# Species distribution and connectivity modelling: scripts to come

This folder is empty on purpose. The species distribution and connectivity
modelling was done by a different author from the rest of the analysis, and the
scripts are not yet in hand. They will be added here.

Nothing else in this repository depends on the code being present, but several
scripts read its outputs, so what belongs here is set out below.

## What this part of the analysis does

From the Methods, in the order the scripts would run:

1. Compile occurrence records from GBIF, U.S. Fish and Wildlife Service survey
   records, and the localities of sequenced individuals. Keep GBIF records whose
   reported coordinate uncertainty is 300 m or less and drop records with no
   uncertainty value, giving 1,487 records, thinned to one per 300-m cell,
   leaving 584.
2. Define the modelling extent as a minimum convex polygon around the thinned
   presences, buffered by 50 km.
3. Fit a distribution model for each of the five known larval host plants
   (*Plantago erecta*, *P. patagonica*, *Collinsia concolor*, *Cordylanthus
   rigidus*, *Sairocarpus coulterianus*), each with its own extent and 10,000
   target-group background points drawn from GBIF Tracheophyta records, then
   combine the five surfaces by taking the per-cell maximum.
4. Fit four down-sampled random forests for the butterfly, 1,000 trees each,
   crossing two factors: with and without the host-plant layer, and 10,000
   background points drawn at random against 10,000 drawn in proportion to a
   kernel density estimate of the occurrences.
5. Assess performance with 3-fold spatial block cross-validation, reporting the
   continuous Boyce index, AUC, and TSS, with thresholds calculated on the
   held-out data in each fold and averaged, weighted by the number of presences
   per fold. Apply the TSS-maximising threshold and the 10th-percentile presence
   threshold.
6. Project each final model to the 1991-2020 normal and to 2071-2100 under
   SSP2-4.5, SSP3-7.0, and SSP5-8.5, and measure extrapolation with MESS and
   SHAPE.
7. Classify persistent habitat per model as cells above that model's TSS
   threshold in every scenario of a set, for two sets (the three future
   scenarios, and those three plus the present), restricted to cells with
   MESS of at least 0 in every scenario of the set.
8. Derive resistance surfaces from the present-day suitability of the model
   fitted with the full predictor set and random background, transformed
   linearly and exponentially, each applied to the unsmoothed surface and to
   surfaces smoothed with a circular moving-window mean at radii of 300, 600,
   1,200, 2,400, and 4,800 m, giving twelve surfaces, and compute pairwise
   resistance distances with Circuitscape.

Software the Methods state: flexsdm v1.4.2, randomForest v4.7-1.2, terra
v1.9-54, ClimateNA v7.30 for the climate layers, and Circuitscape v5.15.0.
Predictor layers are at 300-m resolution in NAD83 / California Albers
(EPSG:3310).

## What the rest of the repository reads from it

| File | Read by | What it is |
|---|---|---|
| `TableS_performance.csv` | `local_r_scripts/supplementary_tables_workbook.R` | cross-validated performance of the four models, Appendix S1 Table S2 |
| `TableS_habitat_loss.csv` | `local_r_scripts/supplementary_tables_workbook.R` | suitable habitat by model, threshold, and scenario, Appendix S1 Table S3 |
| `TableS_efugia_agreement_summary.csv` | `local_r_scripts/supplementary_tables_workbook.R` | area and patch structure of future suitable habitat by level of model agreement, Appendix S1 Table S4 |
| `site_nodes.csv` and the Circuitscape output | `local_r_scripts/mlpe_landscape_models.R` | pairwise resistance distances for the isolation-by-resistance models, Table 1 and Appendix S1 Table S5 |
| the present-day suitability raster | `local_r_scripts/sampling_map_figure.R` | the suitability surface drawn under Figure 1a |
| `bbox_3310.shp`, `bbox_3310_smaller.shp` | `local_r_scripts/map_extent_indicators.R` | the two mapped extents, drawn as the red boxes in the Figure 3 insets |
| the future-suitability rasters | `patch_distance_to_refuge.R`, `assisted_migration_source_combinations.R` | the Gabilan Range refuge patch and its future climate |

Those files are inputs to this repository until the code arrives. The scripts
that read them stop with a clear message when they are absent, except
`supplementary_tables_workbook.R`, which writes the sheets it can and reports
the ones it cannot.
