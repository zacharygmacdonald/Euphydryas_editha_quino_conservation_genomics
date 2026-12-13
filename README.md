# Quino Checkerspot conservation genomics

Code for the analyses reported in the paper on the Quino Checkerspot butterfly
(*Euphydryas editha quino*): variant filtering, population structure,
diversity and inbreeding, demographic history, genotype-environment
association, genomic offset, landscape genomic models, and the species
distribution, novelty, and connectivity models.

## Data

The variant calls and environmental data these scripts read are archived on
Dryad:

> Variant calls and environmental data for the Quino checkerspot butterfly,
> *Euphydryas editha quino*. Dryad, https://doi.org/10.5061/dryad.98sf7m11d

Download the Dryad files into `data/` beside the scripts, unchanged:

```
data/
  quino_snps_filtered.vcf.gz        filtered biallelic SNP set, 59 individuals, 24,152,187 SNPs
  quino_snps_filtered.vcf.gz.tbi
  quino_snps_ldpruned.bed/.bim/.fam LD-pruned subset, 4,833,331 SNPs
  samples.tsv                       individuals, anonymous locality IDs, county, elevation group
  locality_environment.tsv          elevation and the seven environmental variables per locality
  genetic_distance_1minusIBS.tsv    1 minus IBS between the 59 individuals
  resistance_distances_locality.tsv Circuitscape resistance distances between localities
```

These scripts start from the two SNP sets:

- `$VCF` (the filtered VCF): `linkage_disequilibrium_decay.sh`,
  `runs_of_homozygosity.sh`, and `gea_rda_lfmm.sh`.
- `$PRUNED` (the pruned PLINK set): `clustering_faststructure.sh`,
  `clustering_admixture.sh`, `kinship_and_related_pairs.R`, and
  `pca_and_permutation_test.R`.
- `$SNP_PLINK`, the full SNP set in PLINK format, which is not on Dryad but is
  made from the VCF with the same command `biallelic_snp_set_and_ld_pruning.sh`
  uses: `genetic_distance_ibs.sh`, `genetic_distance_metric_comparison.R`, and
  `variant_sharing_between_groups.py`.

```
cd data
plink --vcf quino_snps_filtered.vcf.gz --double-id --allow-extra-chr --keep-allele-order --set-missing-var-ids @:# --make-bed --out quino_snps_filtered
```

The four tables on Dryad are not read by any script. They give, in a
documented form with no coordinates, the values the analyses used:
`genetic_distance_1minusIBS.tsv` is the matrix `genetic_distance_ibs.sh` writes
as `quino_ibs.mdist`; `locality_environment.tsv` holds the values
`locality_environmental_values.py` writes to `mlpe_inputs/`, rounded; and
`resistance_distances_locality.tsv` holds the Circuitscape distances
`mlpe_landscape_models.R` reads, one row per pair of localities.

Several scripts also need the sample metadata, which is withheld because it
holds coordinates (see [Data not included](#data-not-included)), and several
need the masked all-sites VCFs and callable intervals, which are too large to
archive and are rebuilt from the per-sample gVCFs by steps 1 to 4. The table in
[What each script does](#what-each-script-does) lists the inputs of each.

## Authorship

Zachary G. MacDonald (zmacdona@ucr.edu) wrote the genomic, landscape genomic,
offset, and figure scripts. Kentaro Matsunaga (kenmat@g.ucla.edu) wrote the
species distribution, novelty, and connectivity scripts: `sdm_common.R`,
`species_distribution_models.R`, `mess_novelty_surfaces.R`,
`circuitscape_resistance.R`, and `circuitscape_pairwise_resistance.jl`.
Claude (Anthropic) was used to standardize formatting and annotation across
all scripts.

## Paths

Every script, in bash, R, Python, and Julia, finds its files through the same
variables. Each has a default relative to the folder holding the scripts, so
with the data in `data/` nothing needs to be set.

| Variable | Default | What it locates |
|---|---|---|
| `DATA_DIR` | `data/` | input data, laid out as on Dryad |
| `OUT_DIR` | `results/` | everything the scripts write, one subfolder per analysis |
| `VCF` | `$DATA_DIR/quino_snps_filtered.vcf.gz` | filtered SNP set |
| `PRUNED` | `$DATA_DIR/quino_snps_ldpruned` | LD-pruned PLINK set (prefix) |
| `SNP_PLINK` | `$DATA_DIR/quino_snps_filtered` | full SNP set in PLINK format (prefix) |
| `METADATA` | `$DATA_DIR/sample_metadata.csv` | sample metadata, withheld |
| `REFERENCE` | `$DATA_DIR/reference/ilEupEdit1.0.hap1.fna` | reference assembly, with its `.fai` and `.dict` beside it |
| `SAMPLE_MAP` | `$DATA_DIR/gvcf/sample_map.txt` | per-sample gVCFs: sample name, a tab, the gVCF path |
| `CLIMATE_DIR` | `$DATA_DIR/climate` | `climatena_300m_reduced.tif` (present) and `ssp245_2071-2100.tif`, `ssp370_2071-2100.tif`, `ssp585_2071-2100.tif` |
| `REFUGIA_TIF` | `$DATA_DIR/refugia_TSS_futures_mess0.tif` | projected refuge raster |
| `SITES_FILE` | `$DATA_DIR/translocation_sites.csv` | translocation sites, withheld |
| `LAT_CUT` | none | the latitude separating Riverside County from San Diego County, withheld with the coordinates |
| `PSMC_DIR` | none | the PSMC directory, holding `psmc` and `utils/fq2psmcfa` |

The distribution, novelty, and connectivity scripts read their inputs from
`$DATA_DIR/sdm/` and write to `$OUT_DIR/sdm/`. The sampling map reads its map
layers and occurrence records from `$DATA_DIR/map/`.

Small input files are in `inputs/`: the chromosome list (`chromosomes.txt`, 31
chromosomes; chrZ is listed, genotyped by `joint_genotyping.sh`, and skipped by
every later step), the sample lists (`sample_list_quino.txt`
for the 59 individuals, `sample_list_riverside.txt` for the 30 in Riverside
County), the group files (`pop_*.txt`, which `population_group_files.sh`
writes from the metadata), the twenty equal-size Riverside Low subsamples
(`rivlow_subsamples/`, 13 of the 17 Riverside Low individuals each, drawn
without a recorded seed), the
locality elevations (`locality_elevations.tsv`), the scaling constants for
PSMC (`scaling_decisions.tsv`), and the published Appendix Table S12
(`table_S12_published.csv`), which `assisted_migration_permutation_null.R`
checks its observed reductions against.

Running from the gVCFs, step 5 writes the three SNP sets to
`$OUT_DIR/variants/` under the Dryad names. To have later steps read them from
there, set:

```
export VCF=results/variants/quino_snps_filtered.vcf.gz
export PRUNED=results/variants/quino_snps_ldpruned
export SNP_PLINK=results/variants/quino_snps_filtered
```

The elevations in `inputs/locality_elevations.tsv` are rounded to whole
meters, to protect the locations of a federally endangered species. The
paper's results were computed from the unrounded values. Run from the rounded
file, one reported number differs in the third decimal: the partial
correlation between elevation and genomic offset, holding climate change
constant, is 0.635 rather than 0.636 in one of the three scenarios. Nothing
else changes at the precision reported, and no locality crosses the 1,100 m
line that defines the elevation groups. The file holds elevations only, with
no coordinates and no locality names beyond the identifiers used throughout.

## Data not included

| What | Why | Where the scripts expect it |
|---|---|---|
| Filtered SNP set and LD-pruned set | On Dryad (https://doi.org/10.5061/dryad.98sf7m11d) | `$VCF`, `$PRUNED` |
| Locality environment, genetic distance, resistance distance, and sample tables | On Dryad, as documented tables; not read by the scripts | `$DATA_DIR/` |
| Per-sample gVCFs | Size. Produced by the California Conservation Genomics Project variant-calling pipeline, based on snpArcher (Mirchandani et al. 2024, Molecular Biology and Evolution 41: msad270; https://github.com/harvardinformatics/snpArcher), which handled read alignment and per-sample calling | `$SAMPLE_MAP` |
| Joint all-sites VCFs, masked all-sites VCFs, and callable intervals | Size; rebuilt from the gVCFs by steps 1 to 4 | `$OUT_DIR/all_sites/`, `$OUT_DIR/masked/`, `$OUT_DIR/callable/` |
| Reference assembly `ilEupEdit1.0.hap1` (GCA_036937285.1) | Published separately | `$REFERENCE` |
| Sample metadata | Holds locality coordinates for a federally endangered species. The non-geographic columns are on Dryad as `samples.tsv` | `$METADATA`, a CSV with columns `sample`, `location_ID`, `lat`, `lon`, and `exclude` (TRUE for individuals left out); 63 individuals were sequenced, 4 are excluded, and 59 are analyzed |
| Translocation sites | Locate a federally endangered species | `$SITES_FILE`, described below |
| Locality coordinates for Circuitscape | Locate a federally endangered species | `$DATA_DIR/sdm/circuitscape/data/quino_localities_for_SDM.csv`, columns `location_ID`, `county`, `lat`, `lon`, `n_sequenced` |
| Occurrence records for the distribution models: Quino, the five host plants, and the vascular-plant records used as target-group background | Coordinates, and mostly third-party records (GBIF and U.S. Fish and Wildlife Service surveys) | `$DATA_DIR/sdm/occurrences/quino_occurrences_combined.csv`, `$DATA_DIR/sdm/occurrences/raw/<host>.csv`, `$DATA_DIR/sdm/tracheophyta_NA/tracheophyta_north_america.csv` |
| ClimateNA normals and projections, and the soil, terrain, and land-cover layers | Third-party layers, licensed separately | `$CLIMATE_DIR/` for the association and offset scripts; `$DATA_DIR/sdm/climateNA/`, `$DATA_DIR/sdm/climateNAlayers/`, and `$DATA_DIR/sdm/predictors/` for the distribution models |
| Quino study area, `quino_mcp50km.gpkg` (the minimum convex polygon of the occurrence records, buffered by 50 km) | Built from the occurrence records | `$OUT_DIR/sdm/studyarea/quino_mcp50km.gpkg`, written by `species_distribution_models.R` and read by `mess_novelty_surfaces.R` |
| Projected refuge raster | Derived from the distribution model projections; not made by a script in this repository | `$REFUGIA_TIF` |
| Sampling-map layers and records: state outlines, GBIF records, and USFWS Quino records | Third-party, and the records are coordinates | `$DATA_DIR/map/` |
| PSMC binaries | Third-party software | `$PSMC_DIR` |

Qualified researchers can request the coordinates and locality data from the
U.S. Fish and Wildlife Service, Carlsbad Fish and Wildlife Office.

### The withheld site file

`genomic_offset_translocations.R` and `genomic_offset_locality_pairs.R` read
the translocation site coordinates through `SITES_FILE`, a CSV with these
columns. The same file serves both scripts.

| Column | What it holds |
|---|---|
| `site` | the name used for the site in every output |
| `role` | `source` or `recipient` |
| `lat`, `lon` | WGS84 decimal degrees |
| `source_site` | for a recipient, which source supplied it; may be left empty when there is only one source |
| `locality` | for a source, the identifier of the sampled locality it came from |

The pairing of sources and recipients, and the locality each source was
sampled at, are read from this file. Every site, source and recipient alike, is
placed at its own coordinate. The `locality` column is used
only to put each source's site and its sampled locality side by side in
`translocation_environment.csv`; the offsets do not use it.

## Run order

Scripts within one numbered step do not depend on each other. Scripts that work
on one chromosome, sample, K, or replicate at a time take it as an optional
argument; with no argument they process every one in turn, stopping at the
first failure, and then run their combining step.

From the gVCFs to the SNP sets (needs `$SAMPLE_MAP`, `$REFERENCE`, and
`$METADATA`):

1. `joint_genotyping.sh`
2. `depth_bounds_per_individual.sh`
3. `genotype_and_site_filters.sh`
4. `callable_sites_and_heterozygosity.sh`
5. `biallelic_snp_set_and_ld_pruning.sh`
6. `kinship_and_related_pairs.R`
7. `population_group_files.sh`

Structure, diversity, inbreeding, and demographic history:

8. `linkage_disequilibrium_decay.sh`, `clustering_faststructure.sh`,
   `clustering_admixture.sh`, `genetic_distance_ibs.sh`,
   `pca_and_permutation_test.R`
9. `genetic_distance_metric_comparison.R`
10. `pixy_diversity_divergence.sh`
11. `pixy_genomewide_summaries.py`
12. `tajima_d_block_bootstrap.py`
13. `runs_of_homozygosity.sh`
14. `runs_of_homozygosity_per_individual.py`, `runs_of_homozygosity_ages.py`,
    `individual_summary_table.py`
15. `psmc_select_individuals.sh`
16. `psmc_consensus_sequences.sh`
17. `psmc_demographic_history.sh`
18. `psmc_trajectories_and_diagnostics.py`
19. `variant_sharing_between_groups.py`

Species distribution, novelty, and connectivity:

20. `species_distribution_models.R`
21. `mess_novelty_surfaces.R`, `circuitscape_resistance.R surfaces`
22. `circuitscape_pairwise_resistance.jl`
23. `circuitscape_resistance.R matrices`

Association, offset, and assisted migration:

24. `gea_rda_lfmm.sh`, which runs `gea_rda_lfmm.R`
25. `lfmm_diagnostics_and_thresholds.R`, `gea_method_overlap_test.R`,
    `locality_environmental_values.py`
26. `lfmm_all_loci_table.R`, `lfmm_thinned_loci_table.R`
27. `genomic_offset_future_climate.R`
28. `genomic_offset_elevation_and_climate.R`
29. `genomic_offset_translocations.R`
30. `genomic_offset_locality_pairs.R`
31. `assisted_migration_source_combinations.R`
32. `assisted_migration_permutation_null.R`

Landscape genomic models, figure tables, and figures:

33. `mlpe_landscape_models.R`
34. `figure_data_tables.R`
35. `fst_windows_and_chromosome_divergence.py`, `lfmm_manhattan_figure.R`
36. `structure_figure.R`, `diversity_and_inbreeding_figure.R`,
    `variant_sharing_figure.R`, `roh_length_class_figure.R`,
    `divergence_along_genome_figure.R`, `psmc_trajectory_figure.R`,
    `rda_ordination_figure.R`, `lfmm_diagnostic_figure.R`,
    `genomic_offset_figure.R`, `differentiation_figure.R`,
    `sampling_map_figure.R`

`figure_common.R`, `genomic_offset_common.R`, and `sdm_common.R` are helpers,
not run on their own. They are sourced by the figure scripts, by the genomic
offset and source-combination scripts, and by the two distribution model
scripts.

Dependencies that set this order:

- `kinship_and_related_pairs.R` reads the pruned set for the individuals that
  survived the missingness filter. Dropping one of each pair above the
  half-sibling threshold is what reduces the sample to the 59 in
  `inputs/sample_list_quino.txt`, which every step from 3 onward reads, so its
  result is already in that list.
- `locality_environmental_values.py` reads the distance matrix from
  `genetic_distance_ibs.sh` and the environmental values extracted by
  `gea_rda_lfmm.R`.
- `mlpe_landscape_models.R` reads the Circuitscape output of step 22, the
  locality nodes from step 21, and the tables from
  `locality_environmental_values.py`.
- The four offset scripts each need a model's own axis weights, and take them
  from the fit: `gea_rda_lfmm.R` saves both ordinations and both sets of
  eigenvalue proportions, and `genomic_offset_common.R` returns the proportions
  of the requested model; no script refits the RDA.
- `figure_data_tables.R` collects into `$OUT_DIR/figure_tables/` the summary
  tables the figure scripts read, with a manifest and a README describing each.
  `fst_windows_and_chromosome_divergence.py` and `lfmm_manhattan_figure.R` read
  those tables, so they run after it.
- `psmc_trajectories_and_diagnostics.py` reads the per-individual depth from
  `individual_summary_table.py`, so both run before it.
- `differentiation_figure.R` reads the tables `mlpe_landscape_models.R` writes,
  and `sampling_map_figure.R` reads the principal components from
  `pca_and_permutation_test.R` and the present-day suitability from step 20.

## What each script does

| Script | Language | What it does | Reads | Writes |
|---|---|---|---|---|
| `joint_genotyping.sh` | bash, GATK | Joint genotyping of all sites, variant and invariant, from the per-sample gVCFs, per chromosome | `$SAMPLE_MAP`, `$REFERENCE` | `$OUT_DIR/all_sites/` |
| `depth_bounds_per_individual.sh` | bash, bcftools, Python | Genome-wide depth per individual, and the 1st and 99th percentile bounds used for masking, with a floor of 5x | joint VCFs, `$METADATA` | `$OUT_DIR/depth/`, `$OUT_DIR/quino_keep.txt` |
| `genotype_and_site_filters.sh` | bash, bcftools | Per-genotype masking on each individual's own depth bounds and on GQ or RGQ below 20; trims ALT alleles no Quino individual carries; drops indels, spanning deletions, and multiallelic records; applies QUAL at least 30 to records still carrying a SNP after masking; drops records where 90 percent or more of at least 10 called genotypes are heterozygous | joint VCFs, depth bounds | `$OUT_DIR/masked/` |
| `callable_sites_and_heterozygosity.sh` | bash, bcftools | Exact callable intervals per individual, and individual heterozygosity over callable sites | masked VCFs | `$OUT_DIR/callable/` |
| `biallelic_snp_set_and_ld_pruning.sh` | bash, bcftools, PLINK | The biallelic SNP set (missingness below 0.25, minor allele count at least 2), its PLINK form, and LD pruning at r2 0.2 in 50 SNP windows | masked VCFs | `$OUT_DIR/variants/` |
| `kinship_and_related_pairs.R` | R | Kinship between every pair of individuals, estimated with popkin, and the pairs above the half-sibling threshold; one of each pair is dropped, keeping the individual with less missing data | `$PRUNED`, `$METADATA` | `$OUT_DIR/tables/`, `$OUT_DIR/figures/` |
| `population_group_files.sh` | bash, Python | The sample-to-group assignments pixy uses: elevation, county, elevation within Riverside, locality, and five equal-size elevation replicates drawn with seeds 1001 to 1005. The same files are in `inputs/` | `$METADATA`, elevations | `$OUT_DIR/pops/` |
| `linkage_disequilibrium_decay.sh` | bash, PLINK | r2 against physical distance, binned, from thinned SNPs on one autosome | `$VCF` | `$OUT_DIR/ld_decay/` |
| `clustering_faststructure.sh` | bash, fastSTRUCTURE | fastSTRUCTURE over K = 1 to 6, five replicates, with the marginal likelihood per K | `$PRUNED` | `$OUT_DIR/fastSTRUCTURE/` |
| `clustering_admixture.sh` | bash, ADMIXTURE | ADMIXTURE over K = 1 to 6 with cross-validation, keeping the best of five seeds per K by log likelihood | `$PRUNED` | `$OUT_DIR/admixture/` |
| `genetic_distance_ibs.sh` | bash, PLINK | The 1 minus IBS distance matrix over all SNPs (not pruned), and a thinned set with its allele dosages for the metric comparison | `$SNP_PLINK` | `$OUT_DIR/landscape/` |
| `pca_and_permutation_test.R` | R | Principal components on complete-case genotypes, the permutation null for the eigenvalues, the reclustering into five groups, and the test of whether those groups are closer geographically than chance | `$PRUNED`, `$METADATA` | `$OUT_DIR/tables/`, `$OUT_DIR/figures/PCA/` |
| `genetic_distance_metric_comparison.R` | R | 1 minus IBS, Euclidean distance on allele dosages, the proportion of shared alleles, and Rousset's a, compared pairwise by Mantel test with 9,999 permutations | thinned set, `$SNP_PLINK`, `$METADATA` | `$OUT_DIR/landscape/` |
| `pixy_diversity_divergence.sh` | bash, pixy | pi, dXY, FST, and Tajima's D components per window, per chromosome and grouping | masked VCFs, `inputs/pop_*.txt` | `$OUT_DIR/pixy/` |
| `pixy_genomewide_summaries.py` | Python | Genome-wide pi, dXY, and FST by summing components across windows rather than averaging window values, plus Watterson's theta per group | pixy windows | `$OUT_DIR/pixy/genome_wide/` |
| `tajima_d_block_bootstrap.py` | Python | Nucleotide diversity and Tajima's D for the four groups with confidence intervals from a 1 Mb block bootstrap, and for Riverside Low at 13 individuals, from 20 subsamples | pixy windows | `$OUT_DIR/figure_data/` |
| `runs_of_homozygosity.sh` | bash, bcftools | Runs of homozygosity from genotype likelihoods, the runs the paper reports, over the whole autosomes and within each individual's callable intervals. `GT_ONLY=1` uses genotype calls only (`-G30`) and is the sensitivity analysis | `$VCF`, callable intervals | `$OUT_DIR/roh/` |
| `runs_of_homozygosity_per_individual.py` | Python | Per-individual run counts, total run length, and F_ROH by length class, with permutation tests between groups | ROH calls, depth, heterozygosity, `$METADATA` | `$OUT_DIR/roh/` |
| `runs_of_homozygosity_ages.py` | Python | The age in generations implied by each run-length class across a range of recombination rates, since no genetic map exists for this species, and the longest run observed | ROH calls | `$OUT_DIR/supplementary/` |
| `psmc_select_individuals.sh` | bash | One individual per locality, chosen by callable span | callable counts, `$METADATA` | `$OUT_DIR/psmc/` |
| `psmc_consensus_sequences.sh` | bash, bcftools | Diploid consensus sequences per chromosome for the selected individuals | masked VCFs, callable counts | `$OUT_DIR/psmc/consensus/` |
| `psmc_demographic_history.sh` | bash, PSMC | psmcfa input at 100 bp bins and PSMC per individual, 64 intervals under 28 free parameters, at each recombination setting | consensus sequences, `$PSMC_DIR` | `$OUT_DIR/psmc/` |
| `psmc_trajectories_and_diagnostics.py` | Python | Scaled population size trajectories, the fitted theta, rho, and their ratio per individual, the per-interval recombination event counts, and the range of intervals in which every genome has at least 4,000 events | PSMC output, `inputs/scaling_decisions.tsv`, per-individual depth from `individual_summary_table.py` | `$OUT_DIR/supplementary/` |
| `variant_sharing_between_groups.py` | Python | Private and shared polymorphic sites between groups over one fixed set of sites, at equal sample size | `$SNP_PLINK`, `inputs/pop_*.txt`, `$METADATA` | `$OUT_DIR/figure_data/` |
| `species_distribution_models.R` | R | Random forests for the five larval host plants, combined into one host-plant layer by the per-cell maximum, and for Quino, with and without the host-plant layer, under three predictor sets and three bias treatments, projected to 1901 to 1930, the present, and three 2071 to 2100 scenarios | `$DATA_DIR/sdm/` | `$OUT_DIR/sdm/` |
| `sdm_common.R` | R | Helper: file locations, scenarios, predictor stacks and sets, occurrence and background helpers, random forest fitting, and projection, sourced by the two distribution model scripts | | |
| `mess_novelty_surfaces.R` | R | Multivariate environmental similarity (MESS) surfaces for the Quino models, per continuous predictor set, host-plant treatment, bias treatment, and scenario, with the most dissimilar predictor in each cell and a summary per surface | fitted models, host-plant layers, study area, `$DATA_DIR/sdm/` | `$OUT_DIR/sdm/novelty/`, `$OUT_DIR/sdm/summary/mess_summary.csv` |
| `circuitscape_resistance.R` | R | `surfaces`: twelve resistance surfaces (linear and exponential transforms of present suitability at six smoothing radii) and a flat surface, with one Circuitscape INI file each. `matrices`: pairwise resistance matrices for localities and individuals | present suitability, locality coordinates | `$OUT_DIR/sdm/circuitscape/buffer_<km>km/` |
| `circuitscape_pairwise_resistance.jl` | Julia, Circuitscape.jl | Pairwise resistance distances between localities on every surface | INI files and surfaces | `$OUT_DIR/sdm/circuitscape/buffer_<km>km/out/` |
| `gea_rda_lfmm.sh` | bash, PLINK | Builds the genotype matrices for the association analysis (minor allele frequency at least 0.05, no more than 10 percent missing, and an LD-pruned copy), then runs the R script | `$VCF`, `$METADATA`, `$CLIMATE_DIR` | `$OUT_DIR/$GEA_RUN/` |
| `gea_rda_lfmm.R` | R | Redundancy analysis, unconditioned and conditioned on the first three genotype principal components, and LFMM2 with a joint test over predictors and a per-predictor test, under genomic control | genotype matrices, present climate | `$OUT_DIR/$GEA_RUN/` |
| `lfmm_diagnostics_and_thresholds.R` | R | Genomic inflation factors, p-value histograms, QQ points, and the significance threshold per predictor | LFMM2 fits | `$OUT_DIR/supplementary/` |
| `gea_method_overlap_test.R` | R | Whether the overlap between RDA outliers and LFMM2 hits exceeds chance, by a hypergeometric test against the LFMM2 hit rate among the RDA's loci | association fit | `$OUT_DIR/supplementary/` |
| `locality_environmental_values.py` | Python | Locality-level environment and the individual-to-locality table for the landscape models | distance matrix, extracted environment, `$METADATA` | `$OUT_DIR/mlpe_inputs/` |
| `lfmm_all_loci_table.R` | R | Every tested locus with its p-value, with no thinning | LFMM2 fits | `$OUT_DIR/figure_data/` |
| `lfmm_thinned_loci_table.R` | R | A shared background of loci, one per equal-width genomic bin, plus every significant locus | LFMM2 fits | `$OUT_DIR/figure_data/` |
| `genomic_offset_common.R` | R | Helper: the offset axis count, each model's own axis weights by name, the ordination positions, the weighted distance, and the canonical coefficients | | |
| `genomic_offset_future_climate.R` | R | Genomic offset per individual and per locality under three future scenarios, eigenvalue-weighted over the constrained axes | RDA fit, `$CLIMATE_DIR`, `$METADATA` | `$OUT_DIR/offset/` |
| `genomic_offset_elevation_and_climate.R` | R | Whether the offset tracks elevation or the magnitude of projected climate change, and elevation's association once that magnitude is controlled for; also how strongly the genotype principal components the conditioned model uses track elevation and county | offsets, environment, elevations, `$CLIMATE_DIR`, `$METADATA`, `inputs/pop_county.txt` | `$OUT_DIR/supplementary/` |
| `genomic_offset_translocations.R` | R | Offset for the past translocations, each source to each recipient site, with the environmental and genetic (1 minus IBS) distance alongside | RDA fit, offsets, distance matrix, `$SITES_FILE`, `$CLIMATE_DIR` | `$OUT_DIR/translocation_offset/` |
| `genomic_offset_locality_pairs.R` | R | Offset for every pair of localities under both models, and the positions of localities and sites on the constrained axes | RDA fit, offsets, `$SITES_FILE`, `$CLIMATE_DIR` | `$OUT_DIR/locality_pair_offset/` |
| `assisted_migration_source_combinations.R` | R | Candidate source localities and source mixtures for the projected refuge patch, scored by offset | RDA fit, `$REFUGIA_TIF`, `$CLIMATE_DIR` | `$OUT_DIR/source_matching/` |
| `assisted_migration_permutation_null.R` | R | Permutation null for the source-mixing result (Appendix Table S12): whether the reduction a combination gives over the best single source is larger than under permuted genotype-environment associations, and the complete combinations table | source matching results, genotype matrices, `$REFUGIA_TIF`, `inputs/table_S12_published.csv` | `$OUT_DIR/source_matching/` |
| `mlpe_landscape_models.R` | R | Maximum-likelihood population-effects mixed models of genetic distance (1 minus IBS) against distance, resistance, and environment, with model selection, variance partitioning, variable importance, and the permutation test of the environmental term. `R2_RE_COUNT` (default 2) sets how many times the individual random-effect variance enters the marginal R2 denominator; 2 counts both random effects each pair carries | `$OUT_DIR/mlpe_inputs/`, Circuitscape output and `site_nodes.csv` | `$OUT_DIR/tables/` |
| `individual_summary_table.py` | Python | One row per individual: locality, county, elevation group and elevation, mean depth, callable fraction, heterozygosity, and F_ROH (runs of at least 100 kb and quality at least 30 over the analyzed autosomes, the measure Figure 2d plots; runs of every length are kept as `F_ROH_all_runs`) | depth, heterozygosity, ROH summary, `$METADATA` | `$OUT_DIR/figure_data/` |
| `figure_data_tables.R` | R | Collects the tables the figure scripts read into one folder, with a manifest and a README | outputs of the steps above | `$OUT_DIR/figure_tables/` |
| `fst_windows_and_chromosome_divergence.py` | Python | The twenty highest-FST 10 kb windows per contrast and their overlap, under two rankings, and per-chromosome dXY against chromosome length | pixy tables in `figure_tables/` | `$OUT_DIR/supplementary/` |
| `lfmm_manhattan_figure.R` | R | Joint and per-predictor LFMM Manhattan plots | p-values and thresholds in `figure_tables/` | `$OUT_DIR/figures/LFMM/` |
| `figure_common.R` | R | Helper: `save_fig`, which writes every figure as a PDF and a JPEG, and `nice_axis` | | |
| `structure_figure.R` | R | ADMIXTURE and fastSTRUCTURE ancestry proportions at K = 2 to 4, in one sample order, with each program's model selection criterion | `figure_tables` | `$OUT_DIR/figures/structure/` |
| `diversity_and_inbreeding_figure.R` | R | Heterozygosity, nucleotide diversity, Tajima's D, and F_ROH by group | `figure_tables` | `$OUT_DIR/figures/diversity/`, `$OUT_DIR/tables/` |
| `variant_sharing_figure.R` | R | Private and shared variants between groups, at equal sample size | `figure_tables` | `$OUT_DIR/figures/variant_sharing/` |
| `roh_length_class_figure.R` | R | Runs of homozygosity by length class, per group | `figure_tables` | `$OUT_DIR/figures/diversity/`, `$OUT_DIR/tables/` |
| `divergence_along_genome_figure.R` | R | FST and dXY along the chromosomes, per contrast | `figure_tables` | `$OUT_DIR/figures/divergence/` |
| `psmc_trajectory_figure.R` | R | Effective population size through time, for the main setting and the two sensitivities | `figure_tables` | `$OUT_DIR/figures/psmc/` |
| `rda_ordination_figure.R` | R | The redundancy analysis ordination, with site and predictor scores | `figure_tables` | `$OUT_DIR/figures/GEA/` |
| `lfmm_diagnostic_figure.R` | R | p-value histograms, quantile-quantile plots, and the genomic inflation factors | `figure_tables` | `$OUT_DIR/figures/LFMM/` |
| `genomic_offset_figure.R` | R | Genomic offset for the translocation recipients and the locality pairs | `figure_tables` | `$OUT_DIR/figures/genomic_offset/` |
| `differentiation_figure.R` | R | Genetic distance against geographic distance, the partial effect of summer temperature difference, and the variance partition between distance and environment | landscape model tables | `$OUT_DIR/figures/differentiation/` |
| `sampling_map_figure.R` | R | The sampling map over the suitability surface and satellite imagery | principal components, present suitability, `$DATA_DIR/map/` | `$OUT_DIR/figures/map/` |

## Which figure or table each script feeds

| Figure or table | Script |
|---|---|
| Figure 1a, the sampling map | `sampling_map_figure.R` |
| Figure 1e, the principal components | `pca_and_permutation_test.R` |
| The ancestry proportions, a stand-alone figure | `structure_figure.R` |
| Figure 2a to 2d, diversity and inbreeding | `diversity_and_inbreeding_figure.R` |
| Figure 2e and 2f, variant sharing | `variant_sharing_figure.R` |
| Figure 3, the distribution model map | not drawn by a script here; drawn from the projections `species_distribution_models.R` writes |
| Figure 4a to 4c, differentiation and the landscape models | `differentiation_figure.R`, `mlpe_landscape_models.R` |
| Figure 4d and 4e, genomic offset | `genomic_offset_figure.R` |
| Table 1, the landscape models | `mlpe_landscape_models.R` |
| Appendix Figure S1, the eigenvalue null | `pca_and_permutation_test.R` |
| Appendix Figures S2 and S3, pairwise Euclidean distances in principal component space | `pca_and_permutation_test.R` |
| Appendix Figure S4, further principal components | `pca_and_permutation_test.R` |
| Appendix Figure S5, divergence along the genome | `divergence_along_genome_figure.R` |
| Appendix Figures S6 to S8, demographic history | `psmc_trajectory_figure.R` |
| Appendix Figure S9, variable importance | not drawn by a script here; drawn from `importance.csv`, written by `species_distribution_models.R` |
| Appendix Figure S10, MESS | not drawn by a script here; drawn from the surfaces `mess_novelty_surfaces.R` writes |
| Appendix Figure S11, agreement among the four models | not drawn by a script here; drawn from the projections `species_distribution_models.R` writes |
| Appendix Figure S12, LFMM calibration | `lfmm_diagnostic_figure.R` |
| Appendix Figure S13, joint LFMM Manhattan plots, all 59 and Riverside at K = 1 | `lfmm_manhattan_figure.R` (`quino_lfmm_manhattan`) |
| Appendix Figure S14, per-predictor LFMM Manhattan plots | `lfmm_manhattan_figure.R` (`quino_lfmm_manhattan_by_predictor`) |
| Appendix Figure S15, the ordination | `rda_ordination_figure.R` |
| Appendix Figure S16, future habitat in the Gabilan Range | not drawn by a script here; drawn from the projected refuge raster |
| Appendix Table S2, random forest performance | `species_distribution_models.R` |
| Appendix Tables S3 and S4, suitable habitat and future habitat | computed from the projections `species_distribution_models.R` writes |
| Appendix Tables S5 to S8, the landscape models | `mlpe_landscape_models.R` |
| Appendix Table S12, the source-mixing null | `assisted_migration_permutation_null.R` |

## Scripts run more than one way

### `gea_rda_lfmm.sh`

Four runs produced the reported association results. `GEA_RUN` names the
output folder under `$OUT_DIR`; all four used the defaults `MAF=0.05`,
`GENO=0.1`, and `SEED=1`. `KEEP` is applied before the allele frequency and
missingness filters, so the Riverside runs compute both on the 30 individuals
rather than on all 59. `LFMM_FDR` defaults to 0.05 and `LFMM_BLOCK` to 500,000
loci per block.

```
GEA_RUN=GEA bash gea_rda_lfmm.sh
GEA_RUN=GEA_by_predictor LFMM_BY_PREDICTOR=1 bash gea_rda_lfmm.sh
GEA_RUN=GEA_riverside KEEP=inputs/sample_list_riverside.txt N_PC=3 LFMM_BY_PREDICTOR=1 LFMM_UNCOND=1 LFMM_K_SWEEP="1 2 3 4 5" bash gea_rda_lfmm.sh
GEA_RUN=GEA_riverside_k1 KEEP=inputs/sample_list_riverside.txt N_PC=1 LFMM_BY_PREDICTOR=1 LFMM_UNCOND=1 bash gea_rda_lfmm.sh
```

The first is the main analysis of all 59 individuals; the second saves the
per-predictor p-value matrix and z-scores that
`lfmm_diagnostics_and_thresholds.R`, `lfmm_all_loci_table.R`, and
`lfmm_thinned_loci_table.R` read; the third and fourth are Riverside County alone, with the sweep
over K in the third.

### `runs_of_homozygosity.sh`

The paper's runs come from genotype likelihoods (the default). The sensitivity
analysis from genotype calls only is `GT_ONLY=1`, written to its own folder
with `ROH_RUN`, for example `GT_ONLY=1 ROH_RUN=roh_gt bash runs_of_homozygosity.sh`.
Every script that counts runs or computes F_ROH keeps runs of quality at least
30 (`MINQUAL`).

### `psmc_demographic_history.sh`

`R_LIST` sets the recombination settings and defaults to `0.1 0.5 1 5 10 20`.
The paper uses `-r 10` for the primary trajectories and `-r 20` as a
sensitivity analysis;
the choice is recorded in `inputs/scaling_decisions.tsv`.

### `pixy_diversity_divergence.sh`

Run over both window sizes with the default `WINDOWS="10000 20000"`. The
default `POPSETS` covers the four named groupings (elevation, county,
riverside_elev, and locality), and the default `EXTRA_POPGLOB` adds the five
equal-size elevation replicates. Each grouping and window is written to
`$OUT_DIR/pixy/<grouping>_<window>kb/`. The twenty Riverside Low subsamples
that Tajima's D is reported from at equal sample size were run with
`EXTRA_POPGLOB="inputs/rivlow_subsamples/pop_rivlow_sub*.txt" WINDOWS=10000`.

### `lfmm_manhattan_figure.R`

`LFMM_RESOLUTION=all` draws from the table of every tested locus, where it fits
in memory; `LFMM_RESOLUTION=thinned` draws the same panels from the thinned
table as a vector figure.

### The distribution, novelty, and Circuitscape scripts

`CS_BUFFER_KM` (default 20) is the buffer around the localities in km and must
be the same for all three Circuitscape steps. Circuitscape.jl is installed once with
`julia -e 'using Pkg; Pkg.add("Circuitscape")'`.

```
Rscript species_distribution_models.R
Rscript mess_novelty_surfaces.R
CS_BUFFER_KM=20 Rscript circuitscape_resistance.R surfaces
CS_BUFFER_KM=20 julia circuitscape_pairwise_resistance.jl
CS_BUFFER_KM=20 Rscript circuitscape_resistance.R matrices
```

`mlpe_landscape_models.R` reads `buffer_20km/out/*_resistances_3columns.out`
and `buffer_20km/surfaces/site_nodes.csv` under `$OUT_DIR/sdm/circuitscape/`
directly (the 20 km buffer is set in the script), not the matrices of the last
step.

## Software

| Tool | Version | Used by |
|---|---|---|
| GATK | 4.4.0.0 | joint genotyping |
| bcftools | 1.22 | filters, callable sites, ROH, PSMC consensus |
| htslib | 1.22.1 | with bcftools |
| bedtools | 2.30.0 | callable intervals |
| PLINK | 1.90b6.25 | SNP set, LD pruning, LD decay, ADMIXTURE input, distance, association input |
| fastSTRUCTURE | 1.0.1 | clustering |
| ADMIXTURE | 1.3.0 | clustering |
| pixy | 2.2.4 | pi, dXY, FST, Tajima's D components |
| PSMC | 0.6.5-r74 | demographic history |
| R | 4.5.2 | association, offset, assisted migration, figure tables |
| R, vegan | 2.7.2 | redundancy analysis, Mantel tests |
| R, LEA | 3.22.0 | LFMM2 |
| R, terra | 1.8.70 | rasters |
| R, data.table | 1.17.8 | input and output |
| R, genio | 1.1.2 | PLINK format input |
| R, quadprog | 1.5.8 | source mixtures on the convex hull |
| R, flexsdm, randomForest, MASS | | distribution models |
| Julia, Circuitscape.jl | | resistance distances |
| Python | 3.9.18 | variant sharing, locality environment |
| Python, numpy | 2.0.2 | variant sharing |
| Python | 3.6.8 | the scripts that do not need numpy |

pixy 2.2.3 miscounts the `no_snps` column of its FST output, so the pixy script
refuses to run on anything older than 2.2.4. It activates the conda
environment named by `PIXY_ENV` (default `pixy`); set `PIXY_ENV=""` to use the
pixy on `PATH`.

Fixed parameters: mutation rate 2.9e-9 per base per generation, generation time
1 year with 2 years as a sensitivity analysis, PSMC bin size 100 bp. These are in
`inputs/scaling_decisions.tsv`, which `figure_data_tables.R` and
`psmc_trajectories_and_diagnostics.py` read; `psmc_trajectory_figure.R` sets
the same values directly.

## Memory and run time

An upper bound on each script's peak memory use, and its run time on the full
data set. Scripts with no memory figure need
little.

| Script | Memory | Run time |
|---|---|---|
| `joint_genotyping.sh` | 192 GB | hours to days per chromosome |
| `depth_bounds_per_individual.sh` | 8 GB | 1 h 27 m |
| `genotype_and_site_filters.sh` | 4 GB | 2 h 32 m |
| `callable_sites_and_heterozygosity.sh` | 4 GB | 5 s for the combining step |
| `biallelic_snp_set_and_ld_pruning.sh` | 4 GB | 54 m |
| `linkage_disequilibrium_decay.sh` | 32 GB | 3 m |
| `clustering_faststructure.sh` | 32 GB | 1 h 40 m |
| `clustering_admixture.sh` | 32 GB | 1 h 8 m |
| `genetic_distance_ibs.sh` | 32 GB | 21 s |
| `genetic_distance_metric_comparison.R` | 16 GB | 4 m |
| `pixy_diversity_divergence.sh` | 48 GB | 5 m per chromosome |
| `pixy_genomewide_summaries.py` | | 4 m |
| `tajima_d_block_bootstrap.py` | | 2 m |
| `runs_of_homozygosity.sh` | 16 GB | seconds for the combining step |
| `runs_of_homozygosity_per_individual.py` | | seconds |
| `runs_of_homozygosity_ages.py` | | seconds |
| `psmc_consensus_sequences.sh` | 4 GB | 20 m |
| `psmc_demographic_history.sh` | 24 GB | 1 d 3 h |
| `psmc_trajectories_and_diagnostics.py` | | 5 s |
| `variant_sharing_between_groups.py` | | 3 m |
| `locality_environmental_values.py` | | 1 m |
| `gea_rda_lfmm.sh` and `.R` | 128 GB | 3 h 49 m |
| `lfmm_diagnostics_and_thresholds.R` | | 4 m |
| `lfmm_all_loci_table.R` | | 5 m |
| `genomic_offset_future_climate.R` | | 22 s |
| `genomic_offset_elevation_and_climate.R` | | 30 s |
| `genomic_offset_translocations.R` | | 22 s |
| `genomic_offset_locality_pairs.R` | | 22 s |
| `assisted_migration_source_combinations.R` | | 37 s |
| `assisted_migration_permutation_null.R` | | 42 m |
| `figure_data_tables.R` | | 40 s |
| `lfmm_manhattan_figure.R` | | 24 m |

## Random seeds

| Script | Where | Default |
|---|---|---|
| `gea_rda_lfmm.R` | `set.seed` from the `SEED` environment variable | 1 |
| `genomic_offset_elevation_and_climate.R` | `set.seed(1)` before each permutation test, `NPERM` permutations, p = (count + 1) / (NPERM + 1) | 1, with `NPERM` 20000 |
| `tajima_d_block_bootstrap.py` | `SEED`, for the block bootstrap | 1 |
| `variant_sharing_between_groups.py` | `SEED`, for the equal-sample-size draws | 20260922 |
| `assisted_migration_permutation_null.R` | `SEED`, with `set.seed(SEED + p)` per permutation | 20261204 |
| `genetic_distance_metric_comparison.R` | `set.seed(SEED)` at the top, for the 9,999 Mantel permutations | 20261005 |
| `linkage_disequilibrium_decay.sh` | `THIN_SEED`, passed to PLINK thinning | 1 |
| `genetic_distance_ibs.sh` | `THIN_SEED`, passed to PLINK thinning | 1 |
| `population_group_files.sh` | `random.Random(1000 + i)` for equal-size replicate i | 1001 to 1005 |
| `lfmm_thinned_loci_table.R` | `SEED`, for the background draw | 20261002 |
| `roh_length_class_figure.R` | `set.seed(1)` before the jittered points of panel b | 1 |
| `pca_and_permutation_test.R` | `set.seed(1)` at the top, for the eigenvalue and clustering nulls | 1 |
| `diversity_and_inbreeding_figure.R` | `set.seed(1)`, for the locality bootstrap and point jitter | 1 |
| `mlpe_landscape_models.R` | `set.seed` before the permutation test of the environmental term | 20260921 |
| `species_distribution_models.R` | `set.seed` before the host-plant and Quino models; each model's own seed comes from its run label (`label_seed` in `sdm_common.R`) | 20260919 and 20260913 |
| `runs_of_homozygosity_per_individual.py` | `random.Random(1)`, for the permutation tests | 1 |

`clustering_admixture.sh` runs ADMIXTURE with seeds 1 to `NREP` (5) per K and
keeps the run with the highest log likelihood. `clustering_faststructure.sh`
uses the replicate number (1 to 5) as the seed.
