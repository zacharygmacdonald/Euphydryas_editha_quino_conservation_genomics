# Quino checkerspot population genomics

Code that produced the results reported in the paper on the Quino checkerspot
butterfly (*Euphydryas editha quino*). The chain starts from per-sample gVCFs
produced by the California Conservation Genomics Project variant-calling
pipeline, which is based on snpArcher (Mirchandani et al. 2024, Molecular
Biology and Evolution 41: msad270; https://github.com/harvardinformatics/snpArcher).
That pipeline handled read alignment and per-sample variant calling, so neither
is repeated here.

The work was done in two places, and this repository keeps them apart.

- The scripts in the top folder ran on a Slurm cluster. They go from the gVCFs
  to a folder of small summary tables, `paper_data`, which is the hand-off.
- `local_r_scripts/` holds the R scripts that ran on a desktop. Most draw the
  figures and build the tables, but several are analyses in their own right:
  the landscape models behind Table 1, the principal component analysis and its
  permutation test, and the kinship estimates that set the final sample.
- `sdm_scripts/` is a placeholder. The species distribution and connectivity
  modelling was done by another author and its code is not yet in hand. What
  belongs there, and which files the rest of the repository reads from it, are
  set out in `sdm_scripts/PLACEHOLDER.md`.

The cluster scripts were written for Slurm. The scheduler directives and the
`module load` lines have been removed, so each one is a plain shell, R, or
Python program. Two variables locate everything:

```
export BASE=/path/to/project     # where outputs/ and all_sites/ live
export INPUTS=inputs             # the small input files that travel with this code
```

`BASE` defaults to the parent directory and `INPUTS` to `inputs` beside the
scripts. Paths are otherwise relative to `BASE`, and the directory a script
writes to is the directory the next one reads from. Scripts that need the
environmental layers also read `SDM_DIR`, and the PSMC step needs `PSMC_DIR`.

The scripts in `local_r_scripts/` use one variable the same way:

```
export QUINO_DATA=/path/to/analysis/folder   # the folder the paths below are relative to
```

Each sets its working directory to `QUINO_DATA`, which defaults to the current
directory, then reads `Euphydryas/quino/data/paper_data` for the cluster
tables, and writes figures to `Euphydryas/quino/figures` and tables to
`Euphydryas/quino/results`. Two further variables are optional:
`QUINO_SPATIAL` for the state outlines and satellite imagery the maps draw,
and `QUINO_ELEV` for the locality elevations, whose values also travel with
this code as `inputs/locality_elevations.tsv`.

The elevations in that file are rounded to whole metres, to protect the
locations of a federally endangered species. The paper's results were computed
from the unrounded values. Run from the rounded file, one reported number
differs in the third decimal: the partial correlation between elevation and
genomic offset, holding climate change constant, is 0.635 rather than 0.636 in
one of the three scenarios. Nothing else changes at the precision reported, and
no locality crosses the 1,100 m line that defines the elevation groups. The
file holds elevations only, with no coordinates and no locality names beyond
the identifiers already used throughout.

## Data that is not in this repository

| What | Why not here | Where the scripts expect it |
|---|---|---|
| Per-sample gVCFs, the joint call set, and all VCFs | Size, archived separately | `$BASE/all_sites/` |
| Reference assembly `ilEupEdit1.0.hap1` and its index | Size, published separately | `$BASE/reference/` |
| Sample metadata CSV | Holds locality coordinates for a federally endangered species | `$BASE/Euphydryas_metadata_vcf_order.csv` |
| Translocation site coordinates | Locate a federally endangered species | `$INPUTS/translocation_sites.csv`, columns `site, role, lat, lon`, the two sources first and the seven recipients after, `role` exactly `recipient` for the recipients. See the note below on the two source names |
| Occurrence records for the species distribution model | Third-party records, and they are coordinates | `$SDM_DIR/ccgp/results/Occidryas_editha/occ_modelled.rds` |
| ClimateNA present normals and future projections | Third-party layers, licensed separately | `$SDM_DIR/ccgp/predictors/final_predictors/`, `$SDM_DIR/climatena_data/` |
| Projected refugia raster | Third-party layer | `$BASE/data/future_refugia/refugia_TSS_futures_mess0.tif` |
| PSMC, fq2psmcfa, and psmc_plot.pl binaries | Third-party software | `$PSMC_DIR` |

### The withheld site file

The three scripts that read it differ in what they call the two sources, which
is inherited from how they were run for the paper, so pass the file each one
expects through `SITES_FILE`:

- `genomic_offset_axis_weights.R` looks up rows by name and expects `Anza` and
  `McMillan`. It also takes rows 3 to 9 as the recipients, so the order matters.
- `genomic_offset_locality_pairs.R` uses the names only as labels, and was run
  with `Anza` and `McMillan`.
- `genomic_offset_translocations.R` writes the names into its environment table,
  and was run with `Anza_permit` and `McMillan_permit`, because the source
  coordinates there are the permit coordinates rather than where the source
  individuals were sampled.

## Run order

This is the order that was rerun and checked end to end. Scripts within one
numbered step do not depend on each other.

1. `joint_genotyping.sh`
2. `depth_bounds_per_individual.sh`
3. `genotype_and_site_filters.sh`
4. `callable_sites_and_heterozygosity.sh`
5. `biallelic_snp_set_and_ld_pruning.sh`
6. `linkage_disequilibrium_decay.sh`, `clustering_faststructure.sh`,
   `clustering_admixture.sh`, `genetic_distance_ibs.sh`
7. `genetic_distance_metric_comparison.R`
8. `population_group_files.sh`
9. `pixy_diversity_divergence.sh`
10. `pixy_genomewide_summaries.py`
11. `tajima_d_block_bootstrap.py`
12. `runs_of_homozygosity.sh`
13. `runs_of_homozygosity_per_individual.py`
14. `runs_of_homozygosity_ages.py`
15. `psmc_select_individuals.sh`
16. `psmc_consensus_sequences.sh`
17. `psmc_demographic_history.sh`
18. `psmc_trajectories_and_diagnostics.py`
19. `variant_sharing_between_groups.py`
20. `locality_environmental_values.py`
21. `gea_rda_lfmm.sh`, which runs `gea_rda_lfmm.R`
22. `lfmm_diagnostics_and_thresholds.R`
23. `lfmm_all_loci_export.R`
24. `genomic_offset_future_climate.R`
25. `offset_elevation_and_climate_checks.R`
26. `genomic_offset_translocations.R`
27. `genomic_offset_locality_pairs.R`
28. `genomic_offset_axis_weights.R`
29. `supplementary_offset_table.R`
30. `assisted_migration_source_combinations.R`
31. `assisted_migration_tables.R`
32. `assisted_migration_permutation_null.R`
33. `assisted_migration_append_null.R`
34. `patch_distance_to_refuge.R`
35. `package_paper_data.R`
36. `fst_windows_and_chromosome_divergence.sh`, which runs the matching `.py`
37. `package_paper_data.R` again
38. `lfmm_manhattan_plots.R`

Three orderings are worth explaining.

`genomic_offset_future_climate.R` needs the unconditioned ordination's own axis
weights, and `genomic_offset_axis_weights.R`, which writes them to disk, builds
its tables from the earlier script's output. The circle is closed by taking
those weights from the fit itself: `gea_rda_lfmm.R` saves `eig_prop_full`, the
unconditioned model's axis proportions, so the earlier script reads them from
the fit when the weights file does not exist yet and from the file when it
does. The two give the same numbers, because both renormalise the same four
eigenvalues. It stops rather than fall back on the conditioned model's weights,
which is the error that made this fix necessary.

`fst_windows_and_chromosome_divergence.py` reads the windowed pixy tables out
of `paper_data` rather than recomputing them, so the packaging script runs
twice: once to assemble those tables, and once more afterwards to pick up the
four files the window analysis writes. The second pass rewrites everything the
first pass wrote, with the same contents, and adds those four.

`lfmm_manhattan_plots.R` runs last because it draws from the packaged tables.

### The desktop scripts

These run after the cluster chain, in any order, except that
`specimen_table.R` must precede `supplementary_tables_workbook.R`, which reads
its workbook, and `mlpe_landscape_models.R` must precede it as well, for the
same reason. `map_extent_indicators.R` draws over the output of
`sampling_map_figure.R`.

`kinship_and_related_pairs.R` is the exception, and sits inside the cluster
chain rather than after it. It reads the pruned PLINK set that step 5 writes,
for the 62 individuals that survived the missingness filter, and estimates
kinship among them. Dropping one of each pair above the half-sibling threshold
is what reduces the sample to the 59 individuals every later step uses. It was
run at that point, and its result is already baked into the keep list the
cluster scripts read.

## What each script does

| Script | What it does | Reads | Writes |
|---|---|---|---|
| `joint_genotyping.sh` | Joint genotyping of all sites, variant and invariant, from the per-sample gVCFs, one job per scaffold | gVCFs, reference | `all_sites/` |
| `depth_bounds_per_individual.sh` | Genome-wide depth per individual, and the 1st and 99th percentile bounds used for masking, with a floor of 5x | all-sites VCFs | `outputs/v2/depth/` |
| `genotype_and_site_filters.sh` | Per-genotype masking on each individual's own depth bounds and on GQ or RGQ below 20, trims ALT alleles no Quino individual carries, drops indels, spanning deletions and multiallelic records, applies QUAL at least 30 to records still carrying a SNP after masking, and drops records where 90 percent or more of at least 10 called genotypes are heterozygous | all-sites VCFs, metadata | `outputs/v2/masked/` |
| `callable_sites_and_heterozygosity.sh` | Exact callable intervals per individual, and individual heterozygosity over callable sites | masked VCFs | `outputs/v2/callable/` |
| `biallelic_snp_set_and_ld_pruning.sh` | The biallelic SNP set, missingness below 0.25, minor allele count at least 2, the kinship and missingness exclusions applied, then LD pruning at r2 0.2 in 50 SNP windows | masked VCFs | `outputs/v2/variants/` |
| `linkage_disequilibrium_decay.sh` | r2 against physical distance, binned, from thinned SNPs | pruned SNP set | `outputs/v2/ld_decay/` |
| `clustering_faststructure.sh` | fastSTRUCTURE over a range of K, with the marginal likelihood per K | pruned SNP set | `outputs/v2/fastSTRUCTURE/` |
| `clustering_admixture.sh` | ADMIXTURE over a range of K with cross-validation, keeping the best of several seeds per K by log likelihood | pruned SNP set | `outputs/v2/admixture/` |
| `genetic_distance_ibs.sh` | The 1 minus IBS genetic distance matrix between individuals, and the thinned PLINK set the metric comparison uses | pruned SNP set | `outputs/v2/landscape/` |
| `genetic_distance_metric_comparison.R` | 1 minus IBS, Euclidean distance on allele dosages, the proportion of shared alleles, and Rousset's a, compared pairwise by Mantel test with 9,999 permutations | thinned set, metadata | `outputs/v2/landscape/` |
| `population_group_files.sh` | The sample-to-group assignments pixy uses, by locality, county, and elevation band | metadata, elevations | `outputs/v2/pops/` |
| `pixy_diversity_divergence.sh` | pixy per window: pi, dXY, FST, and Tajima's D components, per chromosome and grouping | masked VCFs, group files | `outputs/v2/pixy/` |
| `pixy_genomewide_summaries.py` | Genome-wide pi, dXY, and FST by summing components across windows rather than averaging window values, plus Watterson's theta per group | pixy windows | `outputs/v2/pixy/genome_wide/` |
| `tajima_d_block_bootstrap.py` | Tajima's D per group with confidence intervals from a 1 Mb block bootstrap, and at equal sample size for the elevation contrast | pixy windows | `outputs/v2/figure_data/` |
| `runs_of_homozygosity.sh` | Runs of homozygosity, with and without the genotype mask, over callable sites | masked VCFs, callable intervals | `outputs/v2/roh/` |
| `runs_of_homozygosity_per_individual.py` | Per-individual run counts, total run length, and F_ROH by length class | ROH calls, elevations | `outputs/v2/roh/roh_per_individual.tsv` |
| `runs_of_homozygosity_ages.py` | The age in generations implied by each run-length class, across a range of recombination rates, since no genetic map exists for this species | ROH calls | `outputs/v2/checks/` |
| `psmc_select_individuals.sh` | One individual per locality, chosen by callable span, refusing to proceed unless the count matches | callable intervals | `outputs/v2/psmc/` |
| `psmc_consensus_sequences.sh` | Diploid consensus sequences and psmcfa input at 100 bp bins | masked VCFs, reference | `outputs/v2/psmc/consensus/` |
| `psmc_demographic_history.sh` | PSMC per individual, 64 intervals under 28 free parameters, at each recombination setting | psmcfa | `outputs/v2/psmc/` |
| `psmc_trajectories_and_diagnostics.py` | Scaled population size trajectories, the fitted theta, rho and their ratio per individual, and the per-interval recombination event counts that set where a trajectory can be read | PSMC output, `$INPUTS/scaling_decisions.tsv` | `outputs/v2/checks/` |
| `variant_sharing_between_groups.py` | Private, shared, and fixed allele counts between groups, from the masked genotypes | pruned SNP set, group files | `outputs/v2/figure_data/` |
| `locality_environmental_values.py` | Environmental values at each locality, extracted from the climate rasters | rasters, metadata | `outputs/v2/mlpe_inputs/` |
| `gea_rda_lfmm.sh` | Builds the genotype matrix for the association analysis, then runs the R script | pruned SNP set | `outputs/v2/GEA/` |
| `gea_rda_lfmm.R` | Redundancy analysis, unconditioned and conditioned on geography, and LFMM2 with a joint test over predictors and a per-predictor test, under genomic control | genotype matrix, environment | the directory given as its third argument |
| `lfmm_diagnostics_and_thresholds.R` | Genomic inflation factors, p-value histograms, QQ points, and the significance threshold per predictor | LFMM2 fits | `outputs/v2/checks/` |
| `lfmm_all_loci_export.R` | Every tested locus with its p-value, with no thinning | LFMM2 fits | `outputs/v2/figure_data/` |
| `genomic_offset_future_climate.R` | Genomic offset per individual and per locality under three future scenarios, eigenvalue-weighted over the constrained axes | RDA fit, future rasters | `outputs/v2/offset/` |
| `offset_elevation_and_climate_checks.R` | Whether the offset tracks elevation or the magnitude of projected climate change, and elevation's association once that magnitude is controlled for; also how strongly the genotype principal components track each predictor | offsets, environment, elevations | `outputs/v2/checks/` |
| `genomic_offset_translocations.R` | Offset for the past translocations, each source to each recipient site, with the environmental and genetic distance alongside | RDA fits, offsets, 1 minus IBS, site coordinates | `outputs/v2/translocation_offset/` |
| `genomic_offset_locality_pairs.R` | Offset for every ordered pair of localities under both models, and the positions of localities and sites on the constrained axes | RDA fits, offsets | `outputs/v2/rda_figure_inputs/` |
| `genomic_offset_axis_weights.R` | Refits both ordinations, saves each one's axis eigenvalues, scores and fitted object, and recomputes every offset so that each model uses its own weights | genotype matrix, environment, earlier offsets | `outputs/v2/offset_corrected/` |
| `supplementary_offset_table.R` | The per-locality offset table for the supplement, after checking it reproduces the published correlations | offsets, environment, elevations | `outputs/v2/supp/Table_climate_offsets.csv` |
| `assisted_migration_source_combinations.R` | Candidate source localities and source mixtures for the projected refuge patch, scored by offset, under the climate-only model | RDA fits, refugia raster | `outputs/v2/donor_matching/` |
| `assisted_migration_tables.R` | The two supplement tables, of single sources and of source combinations | source matching results, pair offsets | `outputs/v2/donor_matching/` |
| `assisted_migration_permutation_null.R` | Permutation null for the source-mixing result, asking whether a mixture beats single sources more often than chance | source matching results | `outputs/v2/donor_matching/` |
| `assisted_migration_append_null.R` | Adds the null test columns to the combinations table | null results | `outputs/v2/donor_matching/` |
| `patch_distance_to_refuge.R` | Great-circle distance from the largest projected refuge patch to the northernmost occurrence record and to the northernmost sequenced locality, to the patch centroid and to the nearest patch cell | refugia raster, occurrence records, metadata | `outputs/v2/patch_distance/` |
| `fst_windows_and_chromosome_divergence.sh` and `.py` | The twenty highest-F_ST 10 kb windows per contrast and their overlap, under two rankings, and per-chromosome dXY against chromosome length | packaged pixy window tables | `outputs/v2/checks/` |
| `package_paper_data.R` | Collects every result the figures and tables are built from into one folder, with a manifest and a README | all of the above | `outputs/v2/paper_data/` |
| `lfmm_manhattan_plots.R` | Per-predictor Manhattan plots over every tested locus, at 600 dpi | packaged p-values and thresholds | `outputs/v2/figures/` |

### The desktop scripts

| Script | What it does | Reads | Writes |
|---|---|---|---|
| `kinship_and_related_pairs.R` | Kinship between every pair of the 62 individuals, by the KING-robust estimator, and the pairs above the half-sibling threshold whose exclusion gives the final 59 | pruned PLINK set, metadata, elevations | `quino_kinship.csv`, `quino_related_pairs.csv`, `quino_keep_unrelated.txt` |
| `pca_and_permutation_test.R` | Principal components on complete-case genotypes, the permutation null for the eigenvalues, the reclustering into five groups, and the test of whether those groups are closer geographically than chance | pruned PLINK set, metadata, elevations | `quino_PCA.csv`, `quino_PC_clusters.csv`, `quino_PCA_summary.txt`, figures |
| `mlpe_landscape_models.R` | Maximum-likelihood population-effects mixed models of genetic distance against distance, resistance, and environment, with model selection, variance partitioning, variable importance, and the permutation test of the environmental term | 1 minus IBS matrix, locality environment, resistance distances, elevations | `quino_MLPE_*.csv`, `quino_MLPE_tables.xlsx`, figures |
| `diversity_and_inbreeding_figure.R` | Heterozygosity, nucleotide diversity, Tajima's D, and F_ROH by group, as bars with confidence intervals where the paper reports them | `paper_data` | figure, `quino_diversity_panels.csv` |
| `differentiation_figure.R` | F_ST, dXY, and the genetic distance tree between groups | `paper_data` | figure |
| `divergence_along_genome_figure.R` | F_ST and dXY along the chromosomes, per contrast | `paper_data` | figure |
| `variant_sharing_figure.R` | Private and shared variants between groups, at equal sample size | `paper_data` | figure |
| `roh_length_class_figure.R` | Runs of homozygosity by length class, per group | `paper_data` | figure, `quino_roh_length_classes.csv` |
| `psmc_trajectory_figures.R` | Effective population size through time, for the main setting and the two sensitivities | `paper_data` | figures |
| `rda_ordination_figure.R` | The redundancy analysis ordination, with site and predictor scores | `paper_data` | figure |
| `lfmm_diagnostic_and_manhattan_figures.R` | p-value histograms, quantile-quantile plots, the genomic inflation factors, and the Manhattan plots of the thinned LFMM2 results | `paper_data` | figures |
| `translocation_offset_figure.R` | Genomic offset for the translocation recipients and the locality pairs | `paper_data` | figure |
| `sampling_map_figure.R` | The sampling map over the suitability surface and satellite imagery | `paper_data`, GBIF records, suitability raster, outlines | figure |
| `map_extent_indicators.R` | The extent boxes drawn on the map insets | the two extent shapefiles | figure overlay |
| `specimen_table.R` | The per-specimen table, with locality, elevation, depth, callable sequence, and heterozygosity | `paper_data`, metadata, elevations | `quino_specimen_metadata.xlsx` |
| `supplementary_tables_workbook.R` | Every supplementary table collected into one workbook | `paper_data`, the MLPE workbook, the specimen workbook, the modelling tables | `supplemental_tables.xlsx` |
| `supplementary_text_numbers.R` | The numbers quoted in the supplementary text, recomputed from the packaged tables so they can be checked | `paper_data` | `quino_supplement_numbers.txt` |

Two of the desktop scripts are not here. `concept_plots.R` draws a conceptual
diagram of isolation by distance, resistance, and environment that matches no
figure in the paper. `diversity_plots.R` is an earlier form of
`diversity_and_inbreeding_figure.R`, drawing the same four panels as points
with confidence intervals on all of them; the version kept is the one that
matches Figure 2, where the intervals appear on nucleotide diversity and not on
Tajima's D, and where Tajima's D is taken at equal sample size.

## Which figure or table each script feeds

| Figure or table | Script |
|---|---|
| Figure 1a, the sampling map | `local_r_scripts/sampling_map_figure.R` |
| Figure 1e, the principal components | `local_r_scripts/pca_and_permutation_test.R` |
| Figure 2a to 2d, diversity and inbreeding | `local_r_scripts/diversity_and_inbreeding_figure.R` |
| Figure 2e and 2f, variant sharing | `local_r_scripts/variant_sharing_figure.R` |
| Figure 3, the distribution model and refugia | `sdm_scripts/`, with the insets from `local_r_scripts/map_extent_indicators.R` |
| Figure 4a to 4c, differentiation and the landscape models | `local_r_scripts/differentiation_figure.R`, `local_r_scripts/mlpe_landscape_models.R` |
| Figure 4d and 4e, genomic offset | `local_r_scripts/translocation_offset_figure.R` |
| Table 1, the landscape models | `local_r_scripts/mlpe_landscape_models.R` |
| Appendix Figure S1, the eigenvalue null | `local_r_scripts/pca_and_permutation_test.R` |
| Appendix Figures S2 to S4, further principal components | `local_r_scripts/pca_and_permutation_test.R` |
| Appendix Figure S5, divergence along the genome | `local_r_scripts/divergence_along_genome_figure.R` |
| Appendix Figures S6 to S8, demographic history | `local_r_scripts/psmc_trajectory_figures.R` |
| Appendix Figures S9 to S12, the distribution model | `sdm_scripts/` |
| Appendix Figures S13 to S15, the LFMM2 Manhattan plots | `local_r_scripts/lfmm_diagnostic_and_manhattan_figures.R`, and `lfmm_manhattan_plots.R` for the full-locus versions |
| Appendix Figure S16, the ordination | `local_r_scripts/rda_ordination_figure.R` |
| Appendix Table S1, the specimens | `local_r_scripts/specimen_table.R` |
| Appendix Tables S2 to S4, model performance, habitat loss, and refugia agreement | `sdm_scripts/` |
| Appendix Tables S5 to S8, the landscape models | `local_r_scripts/mlpe_landscape_models.R` |
| Appendix Tables S9 to S12, offset and assisted migration | `supplementary_offset_table.R`, `assisted_migration_tables.R` |
| Every supplementary table, collected | `local_r_scripts/supplementary_tables_workbook.R` |
| The numbers quoted in the supplementary text | `local_r_scripts/supplementary_text_numbers.R` |

## Scripts that were run more than one way

### `gea_rda_lfmm.sh` and `gea_rda_lfmm.R`

Four runs produced the reported association results. The shell script passes
`OUTDIR`, `KEEP`, `MAF` and `GENO` to PLINK and then calls the R script, which
reads the rest from the environment.

| Run | Invocation |
|---|---|
| All 59 individuals, the main analysis | `OUTDIR=$BASE/outputs/v2/GEA KEEP=$INPUTS/sample_list_quino.txt MAF=0.05 GENO=0.1 N_PC=3 SEED=1 ./gea_rda_lfmm.sh` |
| Per-predictor test, all 59 | `OUTDIR=$BASE/outputs/v2/GEA_byvar LFMM_BYVAR=1 N_PC=3 ./gea_rda_lfmm.sh`, and again to `GEA_byvar2`, which also saves the p-value matrix and the z-scores |
| Riverside individuals only | `OUTDIR=$BASE/outputs/v2/GEA_riverside KEEP=$INPUTS/sample_list_riverside.txt N_PC=3 LFMM_BYVAR=1 LFMM_UNCOND=1 ./gea_rda_lfmm.sh` |
| Riverside only, at K = 1, and the K sweep | `OUTDIR=$BASE/outputs/v2/GEA_riverside_k1 KEEP=$INPUTS/sample_list_riverside.txt N_PC=1 LFMM_K_SWEEP="1 2 3 4 5" ./gea_rda_lfmm.sh` |

`--keep` is applied before the allele frequency and missingness filters, so the
Riverside runs compute both on the 30 individuals rather than on all 59.
`LFMM_FDR` defaults to 0.05 and `LFMM_BLOCK` to 500,000 loci per block.

### `psmc_demographic_history.sh`

`R_LIST` sets the recombination settings. The paper uses `-r 10` in the main
figure and `-r 20` as a supplementary check; the run that produced the
published files used `R_LIST="0.1 0.5 1 5 10 20"`, so every setting is on disk
and the choice is recorded in `$INPUTS/scaling_decisions.tsv`.

### `pixy_diversity_divergence.sh`

Run once over both window sizes and all four groupings:
`WINDOWS="10000 20000" POPSETS="elevation county locality" ./pixy_diversity_divergence.sh`,
then again with `POPSETS=riverside_elev` for the within-Riverside elevation
contrast. That gives eight grouping-by-window combinations, each written to
`outputs/v2/pixy/<grouping>_<window>kb/`.

### The offset scripts

Each takes its output directory as its only argument.

| Script | Argument |
|---|---|
| `genomic_offset_future_climate.R` | `$BASE/outputs/v2/GEA/quino_gea.rds $BASE/Euphydryas_metadata_vcf_order.csv $BASE/outputs/v2/offset $SDM_DIR/ccgp/predictors/final_predictors/climatena_300m_reduced.tif ssp245=... ssp370=... ssp585=...` |
| `offset_elevation_and_climate_checks.R` | `$BASE/outputs/v2/checks`, with `NPERM=20000` |
| `genomic_offset_translocations.R` | `$BASE/outputs/v2/translocation_offset` |
| `genomic_offset_locality_pairs.R` | `$BASE/outputs/v2/rda_figure_inputs` |
| `genomic_offset_axis_weights.R` | `$BASE/outputs/v2/offset_corrected` |
| `supplementary_offset_table.R` | `$BASE/outputs/v2/supp/Table_climate_offsets.csv` |
| `assisted_migration_source_combinations.R` | `$BASE/outputs/v2/donor_matching` |
| `assisted_migration_permutation_null.R` | `$BASE/outputs/v2/donor_matching 999` |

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
| R | 4.5.2 | association, offset, assisted migration, packaging |
| R, vegan | 2.7.2 | redundancy analysis, Mantel tests |
| R, LEA | 3.22.0 | LFMM2 |
| R, terra | 1.8.70 | rasters |
| R, data.table | 1.17.8 | input and output |
| R, genio | 1.1.2 | PLINK format input |
| R, quadprog | 1.5.8 | source mixtures on the convex hull |
| Python | 3.9.18 | variant sharing, locality environment |
| Python, numpy | 2.0.2 | variant sharing |
| Python, scipy | 1.13.1 | statistics |
| Python | 3.6.8 | the scripts needing neither numpy nor scipy |

pixy 2.2.3 miscounts the `no_snps` column of its FST output, so the pixy script
refuses to run on anything older than 2.2.4.

The desktop scripts were run under R 4.4, except the two map scripts, whose
headers record no version. The paper states R 4.5.2. The numbers the desktop
scripts produce were not regenerated under 4.5.2 for this repository, so the
version stated in the paper and the version the scripts were run under differ,
and the scripts are shipped as run.

Fixed parameters: mutation rate 2.9e-9 per base per generation, generation time
1 year with 2 and 3 as a sensitivity check, PSMC bin size 100 bp. These live in
`$INPUTS/scaling_decisions.tsv`, which the PSMC and packaging scripts read
rather than hard-coding.

## Resources and run time

As requested of the scheduler, and as observed. Scripts with no memory figure
ran inside another script's allocation or on an interactive session. The
observed time for the 24 scripts fast enough to rerun is the time they took on
the rerun; for the rest it is the time the scheduler recorded for the final
job.

| Script | Memory | Time limit | CPUs | Observed |
|---|---|---|---|---|
| `joint_genotyping.sh` | 192G | 7 d | 8 | per-scaffold array, hours to days |
| `depth_bounds_per_individual.sh` | 8G | 1 d | 2 | 1 h 27 m |
| `genotype_and_site_filters.sh` | 4G | 2 d | 4 | 2 h 32 m |
| `callable_sites_and_heterozygosity.sh` | 4G | 1 d | 2 | 5 s after the array |
| `biallelic_snp_set_and_ld_pruning.sh` | 4G | 1 d | 2 | 54 m |
| `linkage_disequilibrium_decay.sh` | 32G | 6 h | 4 | 3 m |
| `clustering_faststructure.sh` | 32G | 1 d | 2 | 1 h 40 m |
| `clustering_admixture.sh` | 32G | 1 d | 8 | 1 h 8 m |
| `genetic_distance_ibs.sh` | 32G | 12 h | 4 | 21 s |
| `genetic_distance_metric_comparison.R` | 16G | 2 h | 2 | 4 m |
| `pixy_diversity_divergence.sh` | 48G | 2 d | 8 | 5 m per chromosome task |
| `pixy_genomewide_summaries.py` | | | 1 | 4 m |
| `tajima_d_block_bootstrap.py` | | | 1 | 2 m |
| `runs_of_homozygosity.sh` | 16G | 1 d | 2 | seconds after the array |
| `runs_of_homozygosity_per_individual.py` | | | 1 | seconds |
| `runs_of_homozygosity_ages.py` | | | 1 | seconds |
| `psmc_consensus_sequences.sh` | 4G | 1 d | 2 | 20 m |
| `psmc_demographic_history.sh` | 24G | 3 d | 2 | 1 d 3 h |
| `psmc_trajectories_and_diagnostics.py` | | | 1 | 5 s |
| `variant_sharing_between_groups.py` | | | 1 | 3 m |
| `locality_environmental_values.py` | | | 1 | 1 m |
| `gea_rda_lfmm.sh` and `.R` | 128G | 2 d | 8 | 3 h 49 m |
| `lfmm_diagnostics_and_thresholds.R` | | | 1 | 4 m |
| `lfmm_all_loci_export.R` | | | 1 | 5 m |
| `genomic_offset_future_climate.R` | | | 1 | 22 s |
| `offset_elevation_and_climate_checks.R` | | | 1 | 30 s |
| `genomic_offset_translocations.R` | | | 1 | 22 s |
| `genomic_offset_locality_pairs.R` | | | 1 | 22 s |
| `genomic_offset_axis_weights.R` | | | 1 | 2 m 10 s |
| `supplementary_offset_table.R` | | | 1 | 5 s |
| `assisted_migration_source_combinations.R` | | | 1 | 37 s |
| `assisted_migration_tables.R` | | | 1 | 1 s |
| `assisted_migration_permutation_null.R` | | | 1 | 42 m |
| `assisted_migration_append_null.R` | | | 1 | 1 s |
| `patch_distance_to_refuge.R` | | | 1 | 54 s |
| `package_paper_data.R` | | | 1 | 40 s |
| `lfmm_manhattan_plots.R` | | | 1 | 24 m |

## Random seeds

| Script | Where | Default |
|---|---|---|
| `gea_rda_lfmm.R` | `set.seed` from the `SEED` environment variable | 1 |
| `genomic_offset_future_climate.R` | `set.seed(1)` | 1 |
| `offset_elevation_and_climate_checks.R` | `set.seed(1)` before each permutation test, `NPERM` permutations | 1, with `NPERM` 20000 |
| `tajima_d_block_bootstrap.py` | `SEED`, for the block bootstrap | 1 |
| `variant_sharing_between_groups.py` | `SEED`, for the equal-sample-size draws | 20260922 |
| `assisted_migration_permutation_null.R` | `SEED`, with `set.seed(SEED + p)` per permutation | 20261204 |
| `genetic_distance_metric_comparison.R` | `set.seed(SEED)` at the top, for the 9,999 Mantel permutations | 20261005 |
| `linkage_disequilibrium_decay.sh` | `THIN_SEED`, passed to PLINK thinning | 1 |
| `genetic_distance_ibs.sh` | `THIN_SEED`, passed to PLINK thinning | 1 |

`clustering_admixture.sh` runs several ADMIXTURE seeds per K and keeps the run
with the highest log likelihood. The seeds it tries are set in the script.
