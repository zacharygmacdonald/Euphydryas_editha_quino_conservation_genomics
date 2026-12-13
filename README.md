# Quino checkerspot conservation genomics

Code that produced the results reported in the paper on the Quino checkerspot
butterfly (*Euphydryas editha quino*). The chain starts from per-sample gVCFs
produced by the California Conservation Genomics Project variant-calling
pipeline, which is based on snpArcher (Mirchandani et al. 2024, Molecular
Biology and Evolution 41: msad270; https://github.com/harvardinformatics/snpArcher).
That pipeline handled read alignment and per-sample variant calling, so neither
is repeated here.

## Authorship

Zachary G. MacDonald (zmacdona@ucr.edu) wrote the analysis scripts: everything
in the top folder and in `local_r_scripts/`. Kentaro Matsunaga
(kenmat@g.ucla.edu) wrote `sdm_scripts/`, the species distribution and
connectivity modeling. Claude (Anthropic) was used to standardize and format
the scripts.

The work was done in two places, and this repository keeps them apart.

- The scripts in the top folder ran on a Slurm cluster. They go from the gVCFs
  to a folder of small summary tables, `paper_data`, which is the hand-off.
- `local_r_scripts/` holds the R scripts that ran on a desktop. Most draw the
  figures and build the tables, but several are analyses in their own right:
  the landscape models behind Table 1, the principal component analysis and its
  permutation test, and the kinship estimates that set the final sample.
- `sdm_scripts/` holds the species distribution and connectivity modeling,
  done by another author: the host-plant and Quino distribution models, the
  resistance surfaces, and the Circuitscape runs. Its own README gives the
  order and setup, and is the place to look for what that half reads and
  writes. Two things elsewhere in this repository depend on its outputs: the
  Circuitscape `*_resistances_3columns.out` files and `site_nodes.csv`, which
  `local_r_scripts/mlpe_landscape_models.R` reads directly, and the projected
  refuge raster that the two assisted-migration scripts read through
  `REFUGIA_TIF`. The MESS and SHAPE novelty surfaces are computed by
  `quino_shape.R`, which is not yet included.

The cluster scripts were written for Slurm. The scheduler directives and the
`module load` lines are not included, so each one is a plain shell, R, or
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

The elevations in that file are rounded to whole meters, to protect the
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
| Translocation site coordinates | Locate a federally endangered species | `$INPUTS/translocation_sites.csv`, given to the scripts through `SITES_FILE`, with the columns described below |
| Occurrence records for the species distribution model | Third-party records, and they are coordinates | `$SDM_DIR/ccgp/results/Occidryas_editha/occ_modelled.rds` |
| ClimateNA present normals and future projections | Third-party layers, licensed separately | `$SDM_DIR/ccgp/predictors/final_predictors/`, `$SDM_DIR/climatena_data/` |
| Projected refugia raster | Third-party layer | `$BASE/data/future_refugia/refugia_TSS_futures_mess0.tif` |
| PSMC, fq2psmcfa, and psmc_plot.pl binaries | Third-party software | `$PSMC_DIR` |

### The withheld site file

`genomic_offset_translocations.R` and `genomic_offset_locality_pairs.R` read the
translocation site coordinates, which are not in this repository because they
locate a federally endangered species. Supply them through `SITES_FILE` as a
CSV with the columns below, and the same file serves both scripts.

| Column | What it holds |
|---|---|
| `site` | the name used for the site in every output |
| `role` | `source` or `recipient` |
| `lat`, `lon` | WGS84 decimal degrees |
| `source_site` | for a recipient, which source supplied it; may be left empty when there is only one source |
| `locality` | for a source, the identifier of the sampled locality it came from |

No site is named in the code: the pairing, and the locality each source
population was sampled at, both come out of this file. Every site, source and
recipient alike, is placed at its own coordinate. The `locality` column is used
only to put each source's site and its sampled locality side by side in
`translocation_environment.csv`; the offsets do not use it.

## Run order

Scripts within one numbered step do not depend on each other.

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
22. `lfmm_diagnostics_and_thresholds.R`, `gea_method_overlap_test.R`
23. `lfmm_all_loci_export.R`, `lfmm_thinned_export.R`
24. `genomic_offset_future_climate.R`
25. `offset_elevation_and_climate_checks.R`
26. `genomic_offset_translocations.R`
27. `genomic_offset_locality_pairs.R`
28. `assisted_migration_source_combinations.R`
29. `assisted_migration_permutation_null.R`
30. `per_individual_table.py`
31. `package_paper_data.R`
32. `fst_windows_and_chromosome_divergence.py`
33. `lfmm_manhattan_plots.R`

Three dependencies set this order.

The four offset scripts each need a model's own axis weights, and they take
them from the fit: `gea_rda_lfmm.R` saves both ordinations and both sets of
eigenvalue proportions, and `offset_common.R` returns the proportions of the
model it is asked for and stops if they are absent. Nothing refits.

`fst_windows_and_chromosome_divergence.py` reads the windowed pixy tables out
of `paper_data` rather than recomputing them, so the packaging script has to
run before it. Its own four tables stay in `outputs/checks/`, since no figure
script reads them, so the packaging script does not need a second pass.

`lfmm_manhattan_plots.R` runs last because it draws from the packaged tables.

### Order of the desktop scripts

These run after the cluster chain, in any order, except that
`mlpe_landscape_models.R` must precede any figure that reads its tables.

`kinship_and_related_pairs.R` is the exception, and sits inside the cluster
chain rather than after it. It reads the pruned PLINK set that step 5 writes,
for the individuals that survived the missingness filter, and estimates kinship
among them. Dropping one of each pair above the half-sibling threshold is what
reduces the sample to the set every later step uses, so its result is already
in the keep list the cluster scripts read.

`lfmm_manhattan_plots.R` serves both resolutions. Run it with
`LFMM_RESOLUTION=all` on the cluster, where the table of every tested locus
needs the memory, and with `LFMM_RESOLUTION=thinned` anywhere, which draws the
same panels from the thinned table as a vector figure.

## What each script does

| Script | What it does | Reads | Writes |
|---|---|---|---|
| `joint_genotyping.sh` | Joint genotyping of all sites, variant and invariant, from the per-sample gVCFs, one job per scaffold | gVCFs, reference | `all_sites/` |
| `depth_bounds_per_individual.sh` | Genome-wide depth per individual, and the 1st and 99th percentile bounds used for masking, with a floor of 5x | all-sites VCFs | `outputs/depth/` |
| `genotype_and_site_filters.sh` | Per-genotype masking on each individual's own depth bounds and on GQ or RGQ below 20, trims ALT alleles no Quino individual carries, drops indels, spanning deletions and multiallelic records, applies QUAL at least 30 to records still carrying a SNP after masking, and drops records where 90 percent or more of at least 10 called genotypes are heterozygous | all-sites VCFs, metadata | `outputs/masked/` |
| `callable_sites_and_heterozygosity.sh` | Exact callable intervals per individual, and individual heterozygosity over callable sites | masked VCFs | `outputs/callable/` |
| `biallelic_snp_set_and_ld_pruning.sh` | The biallelic SNP set, missingness below 0.25, minor allele count at least 2, the kinship and missingness exclusions applied, then LD pruning at r2 0.2 in 50 SNP windows | masked VCFs | `outputs/variants/` |
| `linkage_disequilibrium_decay.sh` | r2 against physical distance, binned, from thinned SNPs | pruned SNP set | `outputs/ld_decay/` |
| `clustering_faststructure.sh` | fastSTRUCTURE over a range of K, with the marginal likelihood per K | pruned SNP set | `outputs/fastSTRUCTURE/` |
| `clustering_admixture.sh` | ADMIXTURE over a range of K with cross-validation, keeping the best of several seeds per K by log likelihood | pruned SNP set | `outputs/admixture/` |
| `genetic_distance_ibs.sh` | The 1 minus IBS genetic distance matrix between individuals, over all SNPs in the variant set (not pruned), and the thinned PLINK set the metric comparison uses | full SNP set | `outputs/landscape/` |
| `genetic_distance_metric_comparison.R` | 1 minus IBS, Euclidean distance on allele dosages, the proportion of shared alleles, and Rousset's a, compared pairwise by Mantel test with 9,999 permutations | thinned set, metadata | `outputs/landscape/` |
| `population_group_files.sh` | The sample-to-group assignments pixy uses, in five groupings: elevation, county, elevation within Riverside (`riverside_elev`), locality, and five equal-size elevation replicates drawn with seeds 1001 to 1005 | metadata, elevations | `outputs/pops/` |
| `pixy_diversity_divergence.sh` | pixy per window: pi, dXY, FST, and Tajima's D components, per chromosome and grouping | masked VCFs, group files | `outputs/pixy/` |
| `pixy_genomewide_summaries.py` | Genome-wide pi, dXY, and FST by summing components across windows rather than averaging window values, plus Watterson's theta per group | pixy windows | `outputs/pixy/genome_wide/` |
| `tajima_d_block_bootstrap.py` | Nucleotide diversity and Tajima's D for the four groups with confidence intervals from a 1 Mb block bootstrap, and for Riverside Low at 13 individuals, from 20 subsamples | pixy windows | `outputs/figure_data/` |
| `runs_of_homozygosity.sh` | Runs of homozygosity from genotype likelihoods, the runs the paper reports, over the whole autosomes and within each individual's callable intervals. `GT_ONLY=1` uses genotype calls only (`-G30`) and serves only as the sensitivity analysis | variant set, callable intervals | `outputs/roh/` |
| `runs_of_homozygosity_per_individual.py` | Per-individual run counts, total run length, and F_ROH by length class | ROH calls, elevations | `outputs/roh/roh_per_individual.tsv` |
| `runs_of_homozygosity_ages.py` | The age in generations implied by each run-length class, across a range of recombination rates, since no genetic map exists for this species, and the longest run observed | ROH calls | `outputs/checks/` |
| `psmc_select_individuals.sh` | One individual per locality, chosen by callable span, stopping unless the number of localities matches `EXPECT_LOC` | callable counts | `outputs/psmc/` |
| `psmc_consensus_sequences.sh` | Diploid consensus sequences and psmcfa input at 100 bp bins | masked VCFs, reference | `outputs/psmc/consensus/` |
| `psmc_demographic_history.sh` | PSMC per individual, 64 intervals under 28 free parameters, at each recombination setting | psmcfa | `outputs/psmc/` |
| `psmc_trajectories_and_diagnostics.py` | Scaled population size trajectories, the fitted theta, rho and their ratio per individual, the per-interval recombination event counts, and the range of intervals in which every genome has at least 4,000 events | PSMC output, `$INPUTS/scaling_decisions.tsv`, `per_individual.tsv` | `outputs/checks/` |
| `variant_sharing_between_groups.py` | Private, shared, and fixed allele counts between groups, from the masked genotypes | pruned SNP set, group files | `outputs/figure_data/` |
| `locality_environmental_values.py` | Environmental values at each locality, extracted from the climate rasters | rasters, metadata | `outputs/mlpe_inputs/` |
| `gea_rda_lfmm.sh` | Builds the genotype matrix for the association analysis, then runs the R script | pruned SNP set | `outputs/GEA/` |
| `gea_rda_lfmm.R` | Redundancy analysis, unconditioned and conditioned on the first three genotype principal components, and LFMM2 with a joint test over predictors and a per-predictor test, under genomic control | genotype matrix, environment | the directory given as its third argument |
| `lfmm_diagnostics_and_thresholds.R` | Genomic inflation factors, p-value histograms, QQ points, and the significance threshold per predictor | LFMM2 fits | `outputs/checks/` |
| `gea_method_overlap_test.R` | Whether the overlap between RDA outliers and LFMM2 hits exceeds chance, by a hypergeometric test against the LFMM2 hit rate among the RDA's loci | association summary | `outputs/checks/` |
| `lfmm_all_loci_export.R` | Every tested locus with its p-value, with no thinning, as `lfmm_pvalues_all.csv.gz`. Run as `Rscript lfmm_all_loci_export.R $BASE/outputs/figure_data` | LFMM2 fits | `outputs/figure_data/` |
| `lfmm_thinned_export.R` | A shared background of loci, one per equal-width genomic bin, plus every significant locus, as `lfmm_pvalues_thinned.csv` | LFMM2 fits | `outputs/checks/` |
| `offset_common.R` | Not an analysis: the offset axis count, each model's own axis weights by name, the ordination positions, the weighted distance, and the standardization, sourced by every script that computes an offset | | |
| `genomic_offset_future_climate.R` | Genomic offset per individual and per locality under three future scenarios, eigenvalue-weighted over the constrained axes | RDA fit, future rasters | `outputs/offset/` |
| `offset_elevation_and_climate_checks.R` | Whether the offset tracks elevation or the magnitude of projected climate change, and elevation's association once that magnitude is controlled for; also how strongly the genotype principal components track each predictor | offsets, environment, elevations | `outputs/checks/` |
| `genomic_offset_translocations.R` | Offset for the past translocations, each source to each recipient site, with the environmental and genetic distance alongside | RDA fits, offsets, 1 minus IBS, site coordinates | `outputs/translocation_offset/` |
| `genomic_offset_locality_pairs.R` | Offset for every ordered pair of localities under both models, and the positions of localities and sites on the constrained axes | RDA fits, offsets | `outputs/rda_figure_inputs/` |
| `assisted_migration_source_combinations.R` | Candidate source localities and source mixtures for the projected refuge patch, scored by offset, under the climate-only model | RDA fits, refugia raster | `outputs/donor_matching/` |
| `assisted_migration_permutation_null.R` | Permutation null for the source-mixing result (Table S12), asking whether the reduction a combination gives over the best single source is larger than under permuted genotype-environment associations, and the complete combinations table: the best combination of each size with its offset, its reduction against the best single source, the null distribution, and the founder-level offset | source matching results | `outputs/donor_matching/` |
| `per_individual_table.py` | One row per individual: locality, county, elevation group and elevation, mean depth, callable fraction, heterozygosity, and F_ROH (runs of at least 100 kb and quality at least 30 over the analysed autosomes, the measure Figure 2d plots; runs of every length are kept as `F_ROH_all_runs`), as `per_individual.tsv` | metadata, depth bounds, heterozygosity, group files, elevations, ROH summary | `outputs/figure_data/` |
| `fst_windows_and_chromosome_divergence.py` | The twenty highest-F_ST 10 kb windows per contrast and their overlap, under two rankings, and per-chromosome dXY against chromosome length | packaged pixy window tables | `outputs/checks/` |
| `package_paper_data.R` | Collects the files the figure scripts read into one folder, with a manifest and a README describing each. An analysis output that no figure reads is not copied here | all of the above | `outputs/paper_data/` |
| `lfmm_manhattan_plots.R` | Per-predictor Manhattan plots over every tested locus, at 600 dpi | packaged p-values and thresholds | `outputs/figures/` |

### The desktop scripts

| Script | What it does | Reads | Writes |
|---|---|---|---|
| `kinship_and_related_pairs.R` | Kinship between every pair of the 62 individuals, estimated with popkin, and the pairs above the half-sibling threshold; one of each pair is dropped, keeping the individual with less missing data, which gives the final 59 | pruned PLINK set, metadata, elevations | `quino_kinship.csv`, `quino_related_pairs.csv`, `quino_keep_unrelated.txt` |
| `figure_common.R` | Not an analysis: `save_fig`, which writes every figure as a PDF and a JPEG, and `nice_axis`, sourced by the figure scripts beside it | | |
| `lfmm_diagnostic_figures.R` | p-value histograms, quantile-quantile plots, and the genomic inflation factors, which show whether the latent factors control population structure | `paper_data` | figures |
| `pca_and_permutation_test.R` | Principal components on complete-case genotypes, the permutation null for the eigenvalues, the reclustering into five groups, and the test of whether those groups are closer geographically than chance | pruned PLINK set, metadata, elevations | `quino_PCA.csv`, `quino_PC_clusters.csv`, `quino_PCA_summary.txt`, figures |
| `structure_figure.R` | ADMIXTURE and fastSTRUCTURE ancestry proportions as stacked bars at K = 2 to 4, in one sample order, with each program's model selection criterion beside them, as one stand-alone figure (`quino_structure`) | `paper_data` | figure |
| `mlpe_landscape_models.R` | Maximum-likelihood population-effects mixed models of genetic distance against distance, resistance, and environment, with model selection, variance partitioning, variable importance, and the permutation test of the environmental term. `R2_RE_COUNT` (1 or 2, default 2) sets how many times the individual random-effect variance enters the marginal R2 denominator; 2 counts both random effects each pair carries | 1 minus IBS matrix, locality environment, Circuitscape resistances and `site_nodes.csv`, elevations | `quino_MLPE_*.csv`, `quino_MLPE_tables.xlsx` |
| `diversity_and_inbreeding_figure.R` | Heterozygosity, nucleotide diversity, Tajima's D, and F_ROH by group, as bars with confidence intervals where the paper reports them | `paper_data` | figure, `quino_diversity_panels.csv` |
| `differentiation_figure.R` | Genetic distance against geographic distance, the partial effect of summer temperature difference, and the variance partition between distance and environment | `paper_data`, `mlpe_landscape_models.R` output | figure |
| `divergence_along_genome_figure.R` | F_ST and dXY along the chromosomes, per contrast | `paper_data` | figure |
| `variant_sharing_figure.R` | Private and shared variants between groups, at equal sample size | `paper_data` | figure |
| `roh_length_class_figure.R` | Runs of homozygosity by length class, per group | `paper_data` | figure, `quino_roh_length_classes.csv` |
| `psmc_trajectory_figures.R` | Effective population size through time, for the main setting and the two sensitivities | `paper_data` | figures |
| `rda_ordination_figure.R` | The redundancy analysis ordination, with site and predictor scores | `paper_data` | figure |
| `translocation_offset_figure.R` | Genomic offset for the translocation recipients and the locality pairs | `paper_data` | figure |
| `sampling_map_figure.R` | The sampling map over the suitability surface and satellite imagery | `paper_data`, GBIF records, suitability raster, outlines | figure |

## Which figure or table each script feeds

| Figure or table | Script |
|---|---|
| Figure 1a, the sampling map | `local_r_scripts/sampling_map_figure.R` |
| Figure 1e, the principal components | `local_r_scripts/pca_and_permutation_test.R` |
| The ancestry proportions, a stand-alone figure | `local_r_scripts/structure_figure.R` |
| Figure 2a to 2d, diversity and inbreeding | `local_r_scripts/diversity_and_inbreeding_figure.R` |
| Figure 2e and 2f, variant sharing | `local_r_scripts/variant_sharing_figure.R` |
| Figure 4a to 4c, differentiation and the landscape models | `local_r_scripts/differentiation_figure.R`, `local_r_scripts/mlpe_landscape_models.R` |
| Figure 4d and 4e, genomic offset | `local_r_scripts/translocation_offset_figure.R` |
| Table 1, the landscape models | `local_r_scripts/mlpe_landscape_models.R` |
| Appendix Figure S1, the eigenvalue null | `local_r_scripts/pca_and_permutation_test.R` |
| Appendix Figures S2 to S4, further principal components | `local_r_scripts/pca_and_permutation_test.R` |
| Appendix Figure S5, divergence along the genome | `local_r_scripts/divergence_along_genome_figure.R` |
| Appendix Figures S6 to S8, demographic history | `local_r_scripts/psmc_trajectory_figures.R` |
| Figure 3, the distribution model map | not in this repository; drawn from the rasters `sdm_scripts/species_distribution_models.R` writes |
| Appendix Figure S9, variable importance | not in this repository; drawn from `importance.csv`, written by `sdm_scripts/species_distribution_models.R` |
| Appendix Figure S10, MESS | not in this repository; the novelty measures come from `quino_shape.R`, not yet included |
| Appendix Figure S11, agreement among the four models | not in this repository; drawn from the projections `sdm_scripts/species_distribution_models.R` writes |
| Appendix Figure S12, LFMM calibration | `local_r_scripts/lfmm_diagnostic_figures.R` |
| Appendix Figure S13, joint LFMM Manhattan plots, all 59 and Riverside at K = 1 | `lfmm_manhattan_plots.R` (`lfmm_manhattan`) |
| Appendix Figure S14, per-predictor LFMM Manhattan plots | `lfmm_manhattan_plots.R` (`lfmm_manhattan_by_predictor`) |
| Appendix Figure S15, the ordination | `local_r_scripts/rda_ordination_figure.R` |
| Appendix Figure S16, future habitat in the Gabilan Range | not in this repository; drawn from the projected refuge raster |
| Appendix Tables S2 to S4, model performance, habitat loss, and refugia agreement | `sdm_scripts/` |
| Appendix Tables S5 to S8, the landscape models | `local_r_scripts/mlpe_landscape_models.R` |

## Scripts that were run more than one way

### `gea_rda_lfmm.sh` and `gea_rda_lfmm.R`

Four runs produced the reported association results. The shell script passes
`OUTDIR`, `KEEP`, `MAF` and `GENO` to PLINK and then calls the R script, which
reads the rest from the environment.

| Run | Invocation |
|---|---|
| All 59 individuals, the main analysis | `OUTDIR=$BASE/outputs/GEA KEEP=$INPUTS/sample_list_quino.txt MAF=0.05 GENO=0.1 N_PC=3 SEED=1 ./gea_rda_lfmm.sh` |
| Per-predictor test, all 59 | `OUTDIR=$BASE/outputs/GEA_byvar2 LFMM_BYVAR=1 N_PC=3 ./gea_rda_lfmm.sh`, which saves the p-value matrix and the z-scores that the diagnostics and export scripts read |
| Riverside individuals only | `OUTDIR=$BASE/outputs/GEA_riverside KEEP=$INPUTS/sample_list_riverside.txt N_PC=3 LFMM_BYVAR=1 LFMM_UNCOND=1 ./gea_rda_lfmm.sh` |
| Riverside only, at K = 1, and the K sweep | `OUTDIR=$BASE/outputs/GEA_riverside_k1 KEEP=$INPUTS/sample_list_riverside.txt N_PC=1 LFMM_K_SWEEP="1 2 3 4 5" ./gea_rda_lfmm.sh` |

`--keep` is applied before the allele frequency and missingness filters, so the
Riverside runs compute both on the 30 individuals rather than on all 59.
`LFMM_FDR` defaults to 0.05 and `LFMM_BLOCK` to 500,000 loci per block.

### `psmc_demographic_history.sh`

`R_LIST` sets the recombination settings. The paper uses `-r 10` in the main
figure and `-r 20` as a supplementary check; the run that produced the
published files used `R_LIST="0.1 0.5 1 5 10 20"`, so every setting is on disk
and the choice is recorded in `$INPUTS/scaling_decisions.tsv`.

### `pixy_diversity_divergence.sh`

Run over both window sizes with `WINDOWS="10000 20000"`. The default
`POPSETS` covers the four named groupings (elevation, county, riverside_elev,
and locality), and the default `EXTRA_POPGLOB` adds the five equal-size
elevation replicates. Each grouping and window is written to
`outputs/pixy/<grouping>_<window>kb/`. The twenty Riverside Low subsamples that
Tajima's D is reported from at equal sample size were run with
`POPSETS="" EXTRA_POPGLOB="$INPUTS/rivlow_subsamples/pop_rivlow_sub*.txt" WINDOWS=10000`.

### The offset scripts

Each takes its output directory as its first argument, except
`genomic_offset_future_climate.R`, which takes the inputs listed.

| Script | Argument |
|---|---|
| `genomic_offset_future_climate.R` | `$BASE/outputs/GEA/quino_gea.rds $BASE/Euphydryas_metadata_vcf_order.csv $BASE/outputs/offset $SDM_DIR/ccgp/predictors/final_predictors/climatena_300m_reduced.tif ssp245=... ssp370=... ssp585=...` |
| `offset_elevation_and_climate_checks.R` | `$BASE/outputs/checks`, with `NPERM=20000` |
| `genomic_offset_translocations.R` | `$BASE/outputs/translocation_offset` |
| `genomic_offset_locality_pairs.R` | `$BASE/outputs/rda_figure_inputs` |
| `assisted_migration_source_combinations.R` | `$BASE/outputs/donor_matching` |
| `assisted_migration_permutation_null.R` | `$BASE/outputs/donor_matching 999`, with `DONOR_DIR` pointing at the source matching results if they are elsewhere |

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

Fixed parameters: mutation rate 2.9e-9 per base per generation, generation time
1 year with 2 as a sensitivity check, PSMC bin size 100 bp. These live in
`$INPUTS/scaling_decisions.tsv`, which the PSMC and packaging scripts read
rather than hard-coding.

## Resources and run time

Memory, time limit, and CPUs requested, and the observed run time. Scripts
with no memory figure ran inside another script's allocation or in an
interactive session.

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
| `assisted_migration_source_combinations.R` | | | 1 | 37 s |
| `assisted_migration_permutation_null.R` | | | 1 | 42 m |
| `package_paper_data.R` | | | 1 | 40 s |
| `lfmm_manhattan_plots.R` | | | 1 | 24 m |

## Random seeds

| Script | Where | Default |
|---|---|---|
| `gea_rda_lfmm.R` | `set.seed` from the `SEED` environment variable | 1 |
| `offset_elevation_and_climate_checks.R` | `set.seed(1)` before each permutation test, `NPERM` permutations, p = (count + 1) / (NPERM + 1) | 1, with `NPERM` 20000 |
| `tajima_d_block_bootstrap.py` | `SEED`, for the block bootstrap | 1 |
| `variant_sharing_between_groups.py` | `SEED`, for the equal-sample-size draws | 20260922 |
| `assisted_migration_permutation_null.R` | `SEED`, with `set.seed(SEED + p)` per permutation | 20261204 |
| `genetic_distance_metric_comparison.R` | `set.seed(SEED)` at the top, for the 9,999 Mantel permutations | 20261005 |
| `linkage_disequilibrium_decay.sh` | `THIN_SEED`, passed to PLINK thinning | 1 |
| `genetic_distance_ibs.sh` | `THIN_SEED`, passed to PLINK thinning | 1 |
| `population_group_files.sh` | `random.Random(1000 + i)` for equal-size replicate i | 1001 to 1005 |
| `lfmm_thinned_export.R` | `SEED`, for the background draw | 20261002 |

`clustering_admixture.sh` runs several ADMIXTURE seeds per K and keeps the run
with the highest log likelihood. The seeds it tries are set in the script.
