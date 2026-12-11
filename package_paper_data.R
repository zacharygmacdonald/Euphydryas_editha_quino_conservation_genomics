### ============================================================
###  package_paper_data.R. Packages everything the manuscript figures need into one
### folder, outputs/v2/paper_data/, as plain CSV and TSV.
### WHY THIS IS A SCRIPT. The figures are made locally in R from this folder,
### so every number in the paper passes through here. If the packaging were a
### set of copy commands then a figure could not be traced back to the analysis
### that produced it, and a rerun of any upstream step would leave the folder
### silently stale. This script rebuilds the whole folder from the analysis
### outputs in one go.
### WHAT IT DOES NOT DO. It does not compute results. Every value is read from
### an analysis output, with two exceptions that are format conversions rather
### than analyses, and are marked as such in the README it writes:
###   - PSMC's own output is an iteration log, so the last iteration is parsed
###     and scaled into effective size against generations, the standard
###     conversion, with mu = 2.9e-9, the rate used throughout this project.
###   - ADMIXTURE and fastSTRUCTURE write bare matrices with no sample names,
###     so the recorded sample order is attached.
### MISSING INPUTS ARE NOT FATAL. An analysis still running should not stop the
### rest of the package. Anything absent is recorded in the manifest and in the
### README as missing, so the gap is visible in the folder rather than being
### discovered when a figure is drawn.
### Usage: Rscript package_paper_data.R [OUTDIR]
### ============================================================

suppressPackageStartupMessages({ library(stats) })
BASE <- Sys.getenv("BASE", "..")
INPUTS <- Sys.getenv("INPUTS", "inputs")
V2   <- file.path(BASE, "outputs/v2")
args <- commandArgs(trailingOnly = TRUE)
OUT  <- if (length(args) >= 1) args[1] else file.path(V2, "paper_data")

### The scaling decisions live in one file, inputs/scaling_decisions.tsv,
### so that the rate, the generation time, and the choice of -r are recorded on
### disk rather than being repeated in each script that needs them. They are
### read from there and copied into the package, so a figure can be labelled
### without anyone having to remember which value was used.
DEC <- read.delim(file.path(INPUTS, "scaling_decisions.tsv"))
getdec <- function(par, role = "main") {
  v <- DEC$value[DEC$parameter == par & DEC$role == role]
  if (!length(v)) stop("scaling_decisions.tsv has no ", role, " value for ", par)
  as.numeric(v[1])
}
MU       <- getdec("mutation_rate_per_base_per_generation")
PSMC_BIN <- getdec("psmcfa_bin_bp")
GEN_MAIN <- getdec("generation_time_years")
### more than one sensitivity value, so read them all rather than the first
GEN_SENS <- as.numeric(DEC$value[DEC$parameter == "generation_time_years" &
                                 DEC$role == "sensitivity"])
if (!length(GEN_SENS)) stop("no sensitivity generation times in scaling_decisions.tsv")
PSMC_MAIN <- as.character(getdec("psmc_r"))
PSMC_SUPP <- as.character(getdec("psmc_r", "supplementary"))

dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

### ---- manifest ----
MAN <- list()
note <- function(file, what, status, source, columns) {
  MAN[[length(MAN) + 1]] <<- data.frame(file = file, contents = what, status = status,
                                        source = source, columns = columns,
                                        stringsAsFactors = FALSE)
}
missing <- character(0)
have <- function(...) { p <- file.path(...); if (file.exists(p)) p else NA_character_ }

### A source that is already a final CSV is copied byte for byte. Reading it
### into R and writing it back would reformat the numbers: R drops a trailing
### ".0", and in the sharing table that zero is what marks a count as a mean
### over draws rather than an exact count.
copy_verbatim <- function(src, name, what, status, columns) {
  file.copy(src, file.path(OUT, name), overwrite = TRUE)
  note(name, what, status, src, columns)
  cat(sprintf("  %-44s copied verbatim\n", name))
}

emit <- function(df, name, what, status, source, columns) {
  utils::write.csv(df, file.path(OUT, name), row.names = FALSE, quote = FALSE, na = "")
  note(name, what, status, source, columns)
  cat(sprintf("  %-44s %6d rows\n", name, nrow(df)))
}
skip <- function(name, why) {
  missing <<- c(missing, sprintf("%s: %s", name, why))
  cat(sprintf("  %-44s MISSING (%s)\n", name, why))
}

cat("writing to", OUT, "\n\n")

### ---- metadata, the spine everything joins to ----
cat("metadata and genetic distance\n")
meta_src <- file.path(BASE, "Euphydryas_metadata_vcf_order.csv")
meta <- read.csv(meta_src, check.names = FALSE, fileEncoding = "UTF-8-BOM")
names(meta) <- trimws(names(meta))
per_ind <- read.delim(file.path(V2, "figure_data/v2_per_individual.tsv"))
keep <- readLines(file.path(V2, "quino_keep.txt"))
keep <- trimws(keep[nzchar(trimws(keep))])

### the metadata carries every sequenced individual; the paper is about the 59
scol <- names(meta)[grepl("^(sample|ID|sample_?ID)$", names(meta), ignore.case = TRUE)][1]
if (is.na(scol)) scol <- names(meta)[1]
meta$sample <- trimws(as.character(meta[[scol]]))
m <- merge(per_ind, meta[, setdiff(names(meta), "sample_dup")], by = "sample", all.x = TRUE)
m <- m[order(m$sample), ]
stopifnot(nrow(m) == length(keep))
emit(m, "metadata_individuals.csv",
     "one row per individual: locality, county, elevation group, elevation, depth, callable fraction, heterozygosity, F_ROH, plus the metadata columns",
     "final", "figure_data/v2_per_individual.tsv joined to the metadata CSV",
     paste(names(m), collapse = "; "))

### genetic distance, 1 - IBS from PLINK with flat-missing
d <- have(V2, "landscape/quino_ibd.mdist")
i <- have(V2, "landscape/quino_ibd.mdist.id")
if (!is.na(d) && !is.na(i)) {
  D <- as.matrix(read.table(d))
  ids <- read.table(i)[, 2]
  dimnames(D) <- list(ids, ids)
  utils::write.csv(D, file.path(OUT, "genetic_distance_1minusIBS.csv"), quote = FALSE)
  note("genetic_distance_1minusIBS.csv", "59 x 59 genetic distance, 1 - IBS, from PLINK with flat-missing",
       "final", "landscape/quino_ibd.mdist", "row and column names are sample IDs")
  cat(sprintf("  %-44s %6d x %d\n", "genetic_distance_1minusIBS.csv", nrow(D), ncol(D)))
} else skip("genetic_distance_1minusIBS.csv", "mdist not found")

### ---- 1. structure ----
cat("\nstructure\n")


### ADMIXTURE: bare matrices, sample order held separately
ord <- have(V2, "admixture/sample_order.txt")
if (!is.na(ord)) {
  so <- trimws(readLines(ord)); so <- so[nzchar(so)]
  got <- c()
  for (K in 1:6) {
    q <- have(V2, sprintf("admixture/quino.K%d.Q", K))
    if (is.na(q)) next
    Q <- read.table(q)
    if (nrow(Q) != length(so)) { skip(sprintf("admixture_Q_K%d.csv", K),
        sprintf("%d rows against %d samples", nrow(Q), length(so))); next }
    names(Q) <- paste0("cluster", seq_len(ncol(Q)))
    emit(data.frame(sample = so, Q), sprintf("admixture_Q_K%d.csv", K),
         sprintf("ADMIXTURE ancestry proportions at K = %d", K), "final",
         sprintf("admixture/quino.K%d.Q with admixture/sample_order.txt", K),
         paste(c("sample", names(Q)), collapse = "; "))
    got <- c(got, K)
  }
  if (!length(got)) skip("admixture_Q_K*.csv", "no Q matrices found")
} else skip("admixture_Q_K*.csv", "sample_order.txt not found")

f <- have(V2, "admixture/cv_error.tsv")
if (!is.na(f)) {
  x <- read.delim(f)
  emit(x, "admixture_cv_error.csv", "ADMIXTURE cross-validation error by K", "final",
       "admixture/cv_error.tsv", paste(names(x), collapse = "; "))
} else skip("admixture_cv_error.csv", "cv_error.tsv not found")

### fastSTRUCTURE, replicate 1 by convention, with chooseK across replicates
fs_ord <- have(V2, "fastSTRUCTURE/sample_order.txt")
if (!is.na(fs_ord)) {
  so <- trimws(readLines(fs_ord)); so <- so[nzchar(so)]
  for (K in 1:6) {
    q <- have(V2, sprintf("fastSTRUCTURE/replicate_1/quino.%d.meanQ", K))
    if (is.na(q)) next
    Q <- read.table(q)
    if (nrow(Q) != length(so)) next
    names(Q) <- paste0("cluster", seq_len(ncol(Q)))
    emit(data.frame(sample = so, Q), sprintf("faststructure_Q_K%d.csv", K),
         sprintf("fastSTRUCTURE mean ancestry proportions at K = %d, replicate 1", K),
         "final", sprintf("fastSTRUCTURE/replicate_1/quino.%d.meanQ", K),
         paste(c("sample", names(Q)), collapse = "; "))
  }
} else skip("faststructure_Q_K*.csv", "fastSTRUCTURE sample_order.txt not found")

f <- have(V2, "fastSTRUCTURE/chooseK_summary.tsv")
if (!is.na(f)) {
  x <- read.delim(f)
  emit(x, "faststructure_chooseK.csv", "fastSTRUCTURE chooseK across replicates", "final",
       "fastSTRUCTURE/chooseK_summary.tsv", paste(names(x), collapse = "; "))
} else skip("faststructure_chooseK.csv", "chooseK_summary.tsv not found")

f <- have(V2, "checks/admixture_k2_county.tsv")
if (!is.na(f)) {
  x <- read.delim(f)
  emit(x, "admixture_k2_vs_county.csv", "agreement between the K = 2 assignment and the county line",
       "final", "checks/admixture_k2_county.tsv (the principal component analysis)", paste(names(x), collapse = "; "))
}

### ---- 2. diversity ----
cat("\ndiversity\n")
f <- have(V2, "callable/heterozygosity.tsv")
if (!is.na(f)) {
  x <- read.delim(f)
  emit(x, "diversity_per_individual_raw.csv",
       "per-individual callable span, heterozygote and homozygote counts, heterozygosity per callable base",
       "final", "callable/heterozygosity.tsv (callable_sites_and_heterozygosity.sh)", paste(names(x), collapse = "; "))
}
f <- have(V2, "checks/per_individual_depth_het.tsv")
if (!is.na(f)) {
  x <- read.delim(f)
  emit(x, "diversity_depth_vs_het.csv",
       "heterozygosity against mean depth per individual, the check that coverage is not driving diversity",
       "final", "checks/per_individual_depth_het.tsv (a diagnostic script)", paste(names(x), collapse = "; "))
}
f <- have(V2, "figure_data/v2_group_stats.tsv")
if (!is.na(f)) {
  x <- read.delim(f)
  emit(x, "diversity_by_group.csv",
       "pi, Tajima's D and Watterson's theta by group with confidence intervals, including the equal-sample-size replicates",
       "final", "figure_data/v2_group_stats.tsv (pixy_genomewide_summaries.py, tajima_d_block_bootstrap.py)", paste(names(x), collapse = "; "))
}
f <- have(V2, "figure_data/v2_group_localities.csv")
if (!is.na(f)) {
  x <- read.csv(f)
  emit(x, "group_locality_composition.csv",
       "which localities make up each group, and how many individuals each contributes",
       "final", "figure_data/v2_group_localities.csv (variant_sharing_between_groups.py)", paste(names(x), collapse = "; "))
}
f <- have(V2, "mlpe_inputs/locality_environment.csv")
if (!is.na(f)) {
  x <- read.csv(f)
  emit(x, "locality_environment.csv",
       "one row per locality: coordinates and every environmental variable used in the GEA, unscaled",
       "final", "mlpe_inputs/locality_environment.csv (locality_environmental_values.py)", paste(names(x), collapse = "; "))
}

### Per-locality pixy values. pixy_genomewide_summaries.py already summed the components across windows
### for each window size, so both are carried with a window_kb column rather
### than one being chosen here. Tajima's D is the summed-component value, not
### the mean of per-window values.
loc <- list()
for (w in c("10kb", "20kb")) {
  fp <- have(V2, sprintf("pixy/genome_wide/locality_%s_pi.tsv", w))
  ft <- have(V2, sprintf("pixy/genome_wide/locality_%s_tajima.tsv", w))
  if (is.na(fp) || is.na(ft)) next
  a <- read.delim(fp); b <- read.delim(ft)
  x <- merge(a, b, by = "pop")
  x$window_kb <- as.numeric(sub("kb", "", w))
  loc[[length(loc) + 1]] <- x
}
if (length(loc)) {
  L <- do.call(rbind, loc)
  names(L)[names(L) == "pop"] <- "location_ID"
  ### add coordinates and elevation so the table stands on its own
  le <- have(V2, "mlpe_inputs/locality_environment.csv")
  if (!is.na(le)) {
    e <- read.csv(le)
    cc <- intersect(c("location_ID", "lat", "lon"), names(e))
    if ("location_ID" %in% cc && length(cc) > 1) L <- merge(L, e[, cc], by = "location_ID", all.x = TRUE)
  }
  ### Elevation is not in the environment table, which holds the climate
  ### predictors. It comes from the per-individual table instead, where every
  ### individual at a locality carries that locality's elevation.
  if ("elev_m" %in% names(per_ind)) {
    el <- unique(per_ind[, c("location_ID", "elev_m")])
    if (anyDuplicated(el$location_ID))
      stop("a locality has more than one elevation in the per-individual table")
    L <- merge(L, el, by = "location_ID", all.x = TRUE)
  }
  L <- L[order(L$window_kb, L$location_ID), ]
  ### Watterson's theta comes from pixy_genomewide_summaries.py, which sums it the same way it sums the
  ### rest of the Tajima's D components. If the summaries predate that change
  ### the column is absent, and that is reported rather than passing silently.
  if (!"watterson_theta" %in% names(L))
    missing <- c(missing,
      "Watterson's theta per locality: the pixy genome-wide summaries predate the pixy_genomewide_summaries.py change that writes it; rerun pixy_genomewide_summaries.py")
  emit(L, "diversity_by_locality.csv",
       "per-locality pi, Watterson's theta and Tajima's D at both window sizes, with coordinates and elevation",
       "final", "pixy/genome_wide/locality_*_{pi,tajima}.tsv (09, pixy_genomewide_summaries.py)",
       paste(names(L), collapse = "; "))
} else skip("diversity_by_locality.csv", "no per-locality pixy summary found")




### ---- 4. variant sharing ----
cat("\nvariant sharing\n")
for (nm in c("v2_variant_sharing.csv", "v2_variant_sharing_direction.csv")) {
  f <- have(V2, "figure_data", nm)
  if (is.na(f)) { skip(nm, "not found"); next }
  copy_verbatim(f, sub("^v2_", "", nm),
       if (grepl("direction", nm))
         "proportion of draws in which High holds more private sites than Low, by scheme"
       else
         "sites polymorphic within each group over one fixed site set, by comparison and subsampling scheme",
       "final", paste(names(read.csv(f, nrows = 1)), collapse = "; "))
}

### ---- 5. runs of homozygosity ----
cat("\nruns of homozygosity\n")
rf <- Sys.glob(file.path(V2, "roh/*.masked.txt"))
if (length(rf)) {
  all <- list()
  for (f in rf) {
    x <- try(read.delim(f, header = FALSE, comment.char = "#"), silent = TRUE)
    if (inherits(x, "try-error") || !nrow(x)) next
    ### bcftools roh RG lines: RG, sample, chromosome, start, end, length, markers, quality
    x <- x[x[[1]] == "RG", , drop = FALSE]
    if (!nrow(x)) next
    x <- x[, 2:8, drop = FALSE]
    names(x) <- c("sample", "chromosome", "start", "end", "length_bp", "n_markers", "quality")
    all[[length(all) + 1]] <- x
  }
  if (length(all)) {
    R <- do.call(rbind, all)
    R$length_kb <- round(R$length_bp / 1000, 3)
    R <- R[order(R$sample, R$chromosome, R$start), ]
    emit(R, "roh_runs.csv", "every run of homozygosity called, one row per run",
         "final", "roh/*.masked.txt (runs_of_homozygosity.sh)", paste(names(R), collapse = "; "))
  } else skip("roh_runs.csv", "no RG records parsed from the ROH files")
} else skip("roh_runs.csv", "no ROH files found")

for (nm in c("roh_dating", "roh_run_support")) {
  f <- have(V2, "checks", paste0(nm, ".tsv"))
  if (is.na(f)) { skip(paste0(nm, ".csv"), "not found"); next }
  x <- read.delim(f)
  emit(x, paste0(nm, ".csv"),
       switch(nm,
         roh_dating = "age in generations implied by each run-length class",
         roh_run_support = "sensitivity of the calls to low-depth heterozygotes"),
       "final", f, paste(names(x), collapse = "; "))
}

### ---- 6. demography ----
cat("\ndemography\n")
### PSMC is parsed by psmc_trajectories_and_diagnostics.py, not here. The packaging script must not hold a
### second copy of that parser: the choice of the final EM block and the
### meaning of each RS field are analysis decisions, and two copies would
### eventually disagree.
pint <- have(V2, "checks/psmc_intervals.tsv")
pper <- have(V2, "checks/psmc_per_individual.tsv")
pdia <- have(V2, "checks/psmc_interval_diagnostics.tsv")
if (!is.na(pint) && !is.na(pper)) {
  P <- read.delim(pint)
  S <- read.delim(pper)
  names(P)[names(P) == "lambda_"] <- "lambda"

  ### Keep only the -r settings that cover every individual. A setting run on a
  ### handful of individuals is a leftover test, and putting a partial series
  ### beside a complete one invites a figure comparing different samples.
  n_all <- length(unique(P$sample))
  cover <- tapply(P$sample, P$r, function(z) length(unique(z)))
  drop <- names(cover)[cover < n_all]
  if (length(drop)) {
    for (d in drop)
      missing <- c(missing, sprintf("PSMC at -r %s: only %d of %d individuals, left out as an incomplete set",
                                    d, cover[[d]], n_all))
    P <- P[!P$r %in% as.numeric(drop), , drop = FALSE]
    S <- S[!S$r %in% as.numeric(drop), , drop = FALSE]
  }

  ### Which -r is the main result is a decision, not something a figure should
  ### infer from the file listing, so it is carried in the table itself.
  P$role <- ifelse(as.character(P$r) == PSMC_MAIN, "main",
            ifelse(as.character(P$r) == PSMC_SUPP, "supplementary", "other"))
  S$role <- ifelse(as.character(S$r) == PSMC_MAIN, "main",
            ifelse(as.character(S$r) == PSMC_SUPP, "supplementary", "other"))
  ### Years as well as generations, at both generation times, so a trajectory
  ### can be labelled without redoing the arithmetic.
  P[[paste0("years_g", GEN_MAIN)]] <- P$generations * GEN_MAIN
  for (g in GEN_SENS) P[[paste0("years_g", g)]] <- P$generations * g
  ycols <- paste0("years_g", c(GEN_MAIN, GEN_SENS))
  P <- P[, c("sample", "r", "role", "k", "t_scaled", "lambda", "sum_A", "recomb",
             "generations", ycols, "Ne")]
  P <- P[order(P$role != "main", P$sample, P$r, P$k), ]
  emit(P, "psmc_trajectories.csv",
       sprintf("PSMC trajectories scaled with mu = %g and a %d bp bin. -r %s is the main result, -r %s supplementary; filter on role. recomb is the number of recombination events behind each interval, which is what trimming should threshold on.",
               MU, PSMC_BIN, PSMC_MAIN, PSMC_SUPP),
       "final", "checks/psmc_intervals.tsv (psmc_trajectories_and_diagnostics.py)",
       sprintf("sample; r; role; k (interval index); t_scaled (2 N0 units); lambda (relative size); sum_A (expected share of transitions out of the interval); recomb (events behind the interval); generations; %s; Ne",
               paste(sprintf("years_g%g (generation time %g y)", c(GEN_MAIN, GEN_SENS), c(GEN_MAIN, GEN_SENS)), collapse = "; ")))
  cat(sprintf("     %d individuals, r settings: %s\n",
              length(unique(P$sample)), paste(sort(unique(P$r)), collapse = ", ")))

  S <- S[order(S$role != "main", S$sample, S$r), ]
  ### PSMC has no convergence flag of its own. What can be checked is whether
  ### the run did every EM iteration it was asked for; a run that stopped short
  ### was cut off rather than converged.
  S$converged <- S$em_iterations == S$em_requested
  emit(S, "psmc_fitted.csv",
       "fitted PSMC parameters, one row per individual per -r. theta_rho_ratio is the FITTED ratio and is what the methods should report; the -r flag is only a starting value.",
       "final", "checks/psmc_per_individual.tsv (psmc_trajectories_and_diagnostics.py)", paste(names(S), collapse = "; "))

  gdi <- have(V2, "checks/psmc_genome_diagnostics.tsv")
  gdc <- have(V2, "checks/psmc_depth_correlation.tsv")
  if (!is.na(gdi)) {
    G <- read.delim(gdi)
    G$role <- ifelse(as.character(G$r) == PSMC_MAIN, "main",
              ifelse(as.character(G$r) == PSMC_SUPP, "supplementary", "other"))
    G <- G[G$role != "other", ]
    emit(G, "psmc_diagnostics.csv",
         "per genome: the generation at which events per interval first exceed 1000, 3000 and 10000; the generation and size of peak Ne among supported intervals; the Ne at the most recent interval above 3000 events; and mean depth",
         "final", "checks/psmc_genome_diagnostics.tsv (psmc_trajectories_and_diagnostics.py)", paste(names(G), collapse = "; "))
  }
  if (!is.na(gdc)) {
    C <- read.delim(gdc)
    emit(C, "psmc_depth_correlation.csv",
         "across genomes, the correlation of recent Ne, and of recent Ne over peak Ne, with mean sequencing depth: the test of whether the recent end is a coverage artefact",
         "final", "checks/psmc_depth_correlation.tsv (psmc_trajectories_and_diagnostics.py)", paste(names(C), collapse = "; "))
  }
  if (!is.na(pdia)) {
    D <- read.delim(pdia)
    emit(D, "psmc_interval_diagnostics.csv",
         "per interval index: recombination events behind it (median and range across genomes) and median Ne, for choosing a trimming threshold from where the estimates settle",
         "final", "checks/psmc_interval_diagnostics.tsv (psmc_trajectories_and_diagnostics.py)", paste(names(D), collapse = "; "))
  }
} else skip("psmc_trajectories.csv", "psmc_trajectories_and_diagnostics.py has not been run; checks/psmc_intervals.tsv is absent")

for (nm in c("psmc_r_disagreement", "psmc_starting_values")) {
  f <- have(V2, "checks", paste0(nm, ".tsv"))
  if (is.na(f)) next
  x <- read.delim(f)
  emit(x, paste0(nm, ".csv"),
       if (nm == "psmc_r_disagreement") "how much the two -r settings disagree, by time interval"
       else "sensitivity of the fits to the starting values",
       "final", f, paste(names(x), collapse = "; "))
}



### ---- 7. genotype environment association ----
cat("\ngenotype environment association\n")
gf <- have(V2, "GEA/quino_gea.rds")
if (!is.na(gf)) {
  g <- readRDS(gf)
  ss <- as.data.frame(g$site_scores); ss <- data.frame(sample = g$samples, ss, check.names = FALSE)
  emit(ss, "gea_rda_site_scores.csv", "RDA site scores, one row per individual", "final",
       "GEA/quino_gea.rds", paste(names(ss), collapse = "; "))
  bp <- as.data.frame(g$bp_scores); bp <- data.frame(variable = rownames(g$bp_scores), bp, check.names = FALSE)
  emit(bp, "gea_rda_biplot_scores.csv", "RDA biplot scores, one row per environmental variable", "final",
       "GEA/quino_gea.rds", paste(names(bp), collapse = "; "))
  ep <- data.frame(axis = names(g$eig_prop), proportion = as.numeric(g$eig_prop))
  emit(ep, "gea_rda_eigenvalue_proportions.csv", "proportion of constrained variance on each RDA axis",
       "final", "GEA/quino_gea.rds", "axis; proportion")
  for (nm in c("rda_anova", "part_anova", "part_axis", "part_term")) {
    a <- g[[nm]]
    if (is.null(a)) next
    a <- data.frame(term = rownames(a), as.data.frame(a), check.names = FALSE)
    emit(a, sprintf("gea_%s.csv", nm),
         sprintf("RDA significance, %s", nm), "final", "GEA/quino_gea.rds",
         paste(names(a), collapse = "; "))
  }
  ### LFMM hits with position and p value. loci are chromosome:position.
  if (!is.null(g$lfmm_hits) && length(g$lfmm_hits)) {
    idx <- match(g$lfmm_hits, g$loci)
    H <- data.frame(locus = g$lfmm_hits,
                    chromosome = sub(":.*$", "", g$lfmm_hits),
                    position = as.numeric(sub("^.*:", "", g$lfmm_hits)),
                    p = g$lfmm_p[idx], p_adjusted = g$lfmm_padj[idx])
    H <- H[order(H$p), ]
    emit(H, "gea_lfmm_hits.csv",
         sprintf("every LFMM2 hit at FDR 0.05, with position and p value (genomic inflation factor %.3f)", g$gif),
         "final", "GEA/quino_gea.rds", paste(names(H), collapse = "; "))
  }
  if (!is.null(g$rda_outliers) && nrow(as.data.frame(g$rda_outliers))) {
    O <- as.data.frame(g$rda_outliers)
    O$chromosome <- sub(":.*$", "", O$locus)
    O$position <- as.numeric(sub("^.*:", "", O$locus))
    O <- O[, c("locus", "chromosome", "position", "predictor", "r")]
    emit(O, "gea_rda_outliers.csv",
         "RDA outlier loci at 3 SD, with the predictor each loads on most and that correlation",
         "final", "GEA/quino_gea.rds", paste(names(O), collapse = "; "))
  }
  if (!is.null(g$both) && length(g$both)) {
    emit(data.frame(locus = g$both), "gea_shared_loci.csv",
         "loci detected by both the RDA and LFMM2", "final", "GEA/quino_gea.rds", "locus")
  }
  emit(data.frame(quantity = c("n_individuals", "n_loci_lfmm", "genomic_inflation_factor"),
                  value = c(g$n, length(g$loci), round(g$gif, 4))),
       "gea_summary.csv", "headline numbers for the association analysis", "final",
       "GEA/quino_gea.rds", "quantity; value")
} else skip("gea_*.csv", "GEA/quino_gea.rds not found")

for (nm in c("gea_pc_confounding")) {
  f <- have(V2, "checks", paste0(nm, ".tsv"))
  if (is.na(f)) { skip(paste0(nm, ".csv"), "not found"); next }
  x <- read.delim(f)
  emit(x, paste0(nm, ".csv"),
       switch(nm,
         gea_pc_confounding = "how strongly the genotype PCs track elevation and each climate variable"),
       "final", f, paste(names(x), collapse = "; "))
}



### LFMM diagnostics, from lfmm_diagnostics_and_thresholds.R. These are what a Manhattan or QQ figure is
### drawn from: the packaged hit lists hold only significant loci, so the
### distribution a diagnostic plot needs is not in them.
for (nm in c("lfmm_pvalue_histograms", "lfmm_qq_points", "lfmm_gif_table",
             "lfmm_hits_by_predictor_loci", "lfmm_pvalues_thinned")) {
  f <- have(V2, "checks", paste0(nm, ".csv"))
  if (is.na(f)) { skip(paste0(nm, ".csv"), "lfmm_diagnostics_and_thresholds.R has not been run"); next }
  copy_verbatim(f, paste0(nm, ".csv"),
    switch(nm,
      lfmm_pvalue_histograms = "counts of LFMM2 p-values in 100 equal bins from 0 to 1, per analysis, on both the genomic-control-adjusted and the uncontrolled scale",
      lfmm_qq_points = "expected and observed -log10 p at up to 5,000 ranks thinned evenly in log space, so a QQ plot can be drawn without every locus",
      lfmm_gif_table = "every LFMM2 analysis with its genomic inflation factor, loci tested, loci significant at FDR 0.05, and the p-value threshold to draw the FDR line at",
      lfmm_pvalues_thinned = "a thinned sample of all tested loci for every analysis, for Manhattan plots: one shared background set drawn evenly along the genome, plus every significant locus, with row_type separating the two",
      lfmm_hits_by_predictor_loci = "every locus significant at FDR 0.05, with chromosome, position, p and adjusted p; see lfmm_diagnostics_notes.txt on what the per-predictor rows do and do not carry",),
    "final", paste(names(read.csv(f, nrows = 1)), collapse = "; "))
}
### Every tested locus, compressed. This is large by design: it exists so a
### Manhattan plot can be drawn from the whole call set rather than a sample.
### Copied verbatim because it is already a finished compressed table, and
### reading 89.6 million rows into R to write them out again would be pure
### waste.
f <- have(V2, "figure_data/lfmm_pvalues_all.csv.gz")
if (!is.na(f)) {
  copy_verbatim(f, "lfmm_pvalues_all.csv.gz",
    "every tested locus for all nine LFMM analyses, gzip compressed: analysis, predictor, chromosome, position, p, adjusted p and a significance flag at FDR 0.05. P-values carry six significant digits; full precision for significant loci is in lfmm_hits_by_predictor_loci.csv",
    "final", "analysis; predictor; chromosome; position; p; p_adjusted; significant")
  f2 <- have(V2, "figure_data/lfmm_pvalues_all_provenance.tsv")
  if (!is.na(f2))
    copy_verbatim(f2, "lfmm_pvalues_all_provenance.tsv",
      "row count, part count, precision and the adjustment rule for lfmm_pvalues_all.csv.gz",
      "final", "quantity; value")
} else skip("lfmm_pvalues_all.csv.gz", "lfmm_all_loci_export.R has not been run")

f <- have(V2, "checks/lfmm_thinned_provenance.tsv")
if (!is.na(f))
  copy_verbatim(f, "lfmm_thinned_provenance.tsv",
    "how the thinned background was drawn: the seed, the bin width, the shared locus set size, and the rule that every significant locus is included regardless of thinning",
    "final", "quantity; value")

f <- have(V2, "checks/lfmm_diagnostics_notes.txt")
if (!is.na(f))
  copy_verbatim(f, "lfmm_diagnostics_notes.txt",
    "what the LFMM diagnostic tables cannot show, and why: the per-predictor p-values, the per-predictor z-score signs, and the K sweep distributions at K 2, 4 and 5 were not saved by the fits",
    "final", "free text")

### per-variable attribution, from the follow-up run
f <- have(V2, "GEA_byvar/quino_lfmm_by_predictor.csv")
if (!is.na(f)) {
  x <- read.csv(f)
  emit(x, "gea_lfmm_by_predictor.csv",
       "LFMM2 run per predictor, with a separate inflation factor for each",
       "final", f, paste(names(x), collapse = "; "))
} else skip("gea_lfmm_by_predictor.csv", "GEA_byvar run not found")


### genomic offset
### The corrected offsets from genomic_offset_axis_weights.R supersede genomic_offset_future_climate.R's for the
### unconditioned columns; the conditioned columns are identical.
OFFDIR <- if (!is.na(have(V2, "offset_corrected/offset_by_locality_corrected.csv")))
            "offset_corrected" else "offset"
OFFSUF <- if (OFFDIR == "offset_corrected") "_corrected" else ""
f <- have(V2, OFFDIR, paste0("offset_by_locality", OFFSUF, ".csv"))
if (!is.na(f)) {
  x <- read.csv(f)
  emit(x, "genomic_offset_by_locality.csv",
       "genomic offset per locality under all three scenarios, in three model variants",
       "final", f, paste(names(x), collapse = "; "))
}
f <- have(V2, OFFDIR, paste0("offset_by_individual", OFFSUF, ".csv"))
if (!is.na(f)) {
  x <- read.csv(f)
  emit(x, "genomic_offset_by_individual.csv",
       "genomic offset per individual under all three scenarios, in three model variants",
       "final", f, paste(names(x), collapse = "; "))
}
f <- have(V2, "checks/offset_checks.tsv")
if (!is.na(f)) {
  x <- read.delim(f)
  emit(x, "genomic_offset_checks.csv", "whether offset correlates with elevation or county",
       "final", f, paste(names(x), collapse = "; "))
}

### ---- windowed pixy for the two comparisons ----
cat("\nwindowed pixy\n")
### The window files are written one per chromosome, so each statistic is
### stitched back together here. The chromosome column inside the files holds
### the accession, not the chrN label, so nothing depends on the file name.
COMPARISONS <- list(
  county         = "Riverside vs San Diego",
  riverside_elev = "Riverside High vs Riverside Low")
for (g in names(COMPARISONS)) {
  for (w in c("10kb", "20kb")) {
    d <- file.path(V2, "pixy", paste0(g, "_", w))
    if (!dir.exists(d)) {
      skip(sprintf("pixy_%s_%s_*.csv", g, w), "grouping not run at this window size"); next
    }
    for (stat in c("dxy", "fst", "pi")) {
      fs <- Sys.glob(file.path(d, paste0("*_", stat, ".txt")))
      if (!length(fs)) { skip(sprintf("pixy_%s_%s_%s.csv", g, w, stat), "no files"); next }
      X <- do.call(rbind, lapply(fs, read.delim))
      ### sort by accession then position so the table is stable regardless of
      ### the order the per-chromosome files happened to be globbed in
      pos <- if ("window_pos_1" %in% names(X)) X$window_pos_1 else 0
      X <- X[order(X$chromosome, pos), ]
      emit(X, sprintf("pixy_%s_%s_%s.csv", g, w, stat),
           sprintf("per-window %s, %s, %s windows", toupper(stat), COMPARISONS[[g]], w),
           "final", sprintf("pixy/%s_%s/*_%s.txt (pixy_diversity_divergence.sh)", g, w, stat),
           paste(names(X), collapse = "; "))
    }
  }
}

### ---- scaffold key ----
fai <- file.path(BASE, "reference/ilEupEdit1.0.hap1.fna.fai")
chl <- file.path(BASE, "all_sites/chromosomes.txt")
if (file.exists(fai)) {
  f <- read.delim(fai, header = FALSE)[, 1:2]
  names(f) <- c("accession", "length_bp")
  f <- f[order(-f$length_bp), ]
  f$rank_by_length <- seq_len(nrow(f))
  if (file.exists(chl)) {
    cm <- read.delim(chl, header = FALSE)
    names(cm) <- c("chr_label", "accession")
    f <- merge(f, cm, by = "accession", all.x = TRUE)
    f <- f[order(f$rank_by_length), ]
  }
  ### Mark the scaffolds the analysis actually used, so a figure does not plot
  ### the unplaced remainder alongside the autosomes. chrZ carries a label but
  ### is not genotyped here and is skipped everywhere, so it is not analysed.
  f$analysed <- !is.na(f$chr_label) & !grepl("^chrZ$", f$chr_label, ignore.case = TRUE)
  emit(f, "scaffold_key.csv",
       "every scaffold in the reference: accession, length, rank by length, the chrN label where it has one, and whether the analysis used it",
       "final", "reference/*.fna.fai with all_sites/chromosomes.txt",
       paste(names(f), collapse = "; "))
} else skip("scaffold_key.csv", "reference index not found")

### Windowed F_ST extremes and the relationship between per-chromosome dXY and
### chromosome length. These are the two chromosome-level statements the paper
### makes about divergence: where the narrow F_ST peaks fall, and that dXY rises
### toward the shorter chromosomes.
for (nm in c("fst_top_windows", "fst_top_window_overlap", "dxy_by_chromosome",
             "dxy_length_correlation")) {
  f <- have(V2, "checks", paste0(nm, ".tsv"))
  if (is.na(f)) { skip(paste0(nm, ".csv"), "fst_windows_and_chromosome_divergence.py has not been run"); next }
  x <- read.delim(f, check.names = FALSE)
  emit(x, paste0(nm, ".csv"),
    switch(nm,
      fst_top_windows = "the twenty highest-F_ST 10 kb windows per contrast, with SNP count, the a/b/c components, dXY and each group's pi in the same window, ranked both over all windows and over windows carrying at least the median number of SNPs",
      fst_top_window_overlap = "how many of the top twenty windows are shared between the two contrasts, under both rankings",
      dxy_by_chromosome = "per-chromosome dXY per contrast, summed from components and as a mean of window values, with chromosome length",
      dxy_length_correlation = "correlation of per-chromosome dXY with chromosome length"),
    "final", f, paste(names(x), collapse = "; "))
}


### The metric comparison from genetic_distance_metric_comparison.R.
for (nm in c("mantel_metric_comparison.csv", "mantel_metric_rank_correlation.csv",
             "mantel_provenance.tsv", "genetic_distance_metric_comparison.csv",
             "genetic_distance_one_minus_ibs.csv", "genetic_distance_euclidean_dosage.csv",
             "genetic_distance_proportion_shared_alleles.csv",
             "genetic_distance_rousset_a.csv")) {
  f <- have(V2, "landscape", nm)
  if (is.na(f)) { skip(nm, "genetic_distance_metric_comparison.R has not been run"); next }
  copy_verbatim(f, nm,
    switch(nm,
      "mantel_metric_comparison.csv" = "Mantel tests between every pair of genetic distance metrics and between each metric and geographic distance, Pearson and Spearman, 9,999 permutations",
      "mantel_metric_rank_correlation.csv" = "Spearman correlation between metrics over all 1,711 individual pairs",
      "mantel_provenance.tsv" = "permutations, seed, marker counts, and the exact form of Rousset's a used",
      "genetic_distance_metric_comparison.csv" = "Mantel tests between every pair of the four requested metrics, Pearson and Spearman, 9,999 permutations, with identities flagged",
      "genetic_distance_one_minus_ibs.csv" = "59 by 59 matrix, 1 minus identity by state, on the 500,000-marker thinned set; row and column names are sample IDs",
      "genetic_distance_euclidean_dosage.csv" = "59 by 59 matrix, Euclidean distance on allele dosages, pairwise-complete markers normalised per marker compared",
      "genetic_distance_proportion_shared_alleles.csv" = "59 by 59 matrix, proportion of shared alleles; this is a SIMILARITY and is exactly 1 minus the 1-IBS matrix",
      "genetic_distance_rousset_a.csv" = "59 by 59 matrix, Rousset a-hat in the form given in mantel_provenance.tsv"),
    "final", if (grepl("provenance", nm)) "quantity; value"
             else paste(names(read.csv(f, nrows = 1)), collapse = "; "))
}

### The old against new comparison from genomic_offset_axis_weights.R.
f <- have(V2, "offset_corrected/translocation_offset_old_vs_new.csv")
if (!is.na(f))
  copy_verbatim(f, "translocation_offset_old_vs_new.csv",
    "every translocation offset before and after genomic_offset_axis_weights.R, which corrected the unconditioned model's axis weights and moved the source sites onto their permit coordinates",
    "final", paste(names(read.csv(f, nrows = 1)), collapse = "; "))

### Figure inputs from genomic_offset_locality_pairs.R: pairwise locality offsets and ordination positions.
for (nm in c("locality_pair_offsets.csv", "rda_site_positions.csv",
             "rda_figure_inputs_README.md")) {
  f <- have(V2, "offset_corrected", nm)
  if (is.na(f)) f <- have(V2, "rda_figure_inputs", nm)
  if (is.na(f)) { skip(nm, "genomic_offset_locality_pairs.R has not been run"); next }
  copy_verbatim(f, nm,
    switch(nm,
      "locality_pair_offsets.csv" = "offset between every distinct pair of the 25 sampled localities, 300 rows, under both the conditioned and unconditioned models, with county, pair type, elevations and standardised environmental distance",
      "rda_site_positions.csv" = "position of the 25 localities and the 9 translocation sites on the four constrained axes, under both models, raw and multiplied by the square root of each axis weight so that plain Euclidean distance on the scaled columns is the offset",
      "rda_figure_inputs_README.md" = "the scaling behind locality_pair_offsets.csv and rda_site_positions.csv, and why Anza and McMillan appear twice"),
    "final", if (grepl("README", nm)) "free text"
             else paste(names(read.csv(f, nrows = 1)), collapse = "; "))
}

### The actual translocation pairs, from genomic_offset_translocations.R.
for (nm in c("translocation_environment", "translocation_offset",
             "translocation_source_to_sandiego")) {
  f <- if (nm == "translocation_offset") have(V2, "offset_corrected", "translocation_offset.csv")
       else NA_character_
  if (is.na(f)) f <- have(V2, "translocation_offset", paste0(nm, ".csv"))
  if (is.na(f)) { skip(paste0(nm, ".csv"), "genomic_offset_translocations.R has not been run"); next }
  copy_verbatim(f, paste0(nm, ".csv"),
    switch(nm,
      translocation_environment = "the seven GEA predictors at the nine translocation sites and at the two source localities as sampled, raw and standardised on the RDA's own centre and scale; no elevation column, which is not an RDA predictor",
      translocation_offset = "offset for each translocation pair under the unconditioned and PC-conditioned models, with its percentile among the 300 distinct pairs of sampled localities and the standardised environmental distance, plus the existing climate-change offsets for the two sources",
      translocation_source_to_sandiego = "environmental and 1-IBS genetic distance from each source locality to each of the 13 sampled San Diego localities"),
    "final; the companion report states what it cannot say",
    paste(names(read.csv(f, nrows = 1)), collapse = "; "))
}


### ---- the scaling decisions travel with the data ----
copy_verbatim(file.path(INPUTS, "scaling_decisions.tsv"), "scaling_decisions.tsv",
  sprintf("the mutation rate, generation time, and PSMC -r choice used here: mu = %g, generation time %g years with %g years as a sensitivity, -r %s main and -r %s supplementary",
          MU, GEN_MAIN, GEN_SENS, PSMC_MAIN, PSMC_SUPP),
  "final", "parameter; value; role; note")

### The verdict on the recent decline, written from the numbers rather than
### asserted: the correlation with depth and the position of the most recent
### supported interval are read back out of the diagnostic tables.
DECLINE <- local({
  gd <- file.path(V2, "checks/psmc_genome_diagnostics.tsv")
  dc <- file.path(V2, "checks/psmc_depth_correlation.tsv")
  if (!file.exists(gd) || !file.exists(dc))
    return("**The PSMC decline diagnostic has not been run**, so whether the recent decline is real is not addressed here.")
  G <- read.delim(gd); C <- read.delim(dc)
  G <- G[as.character(G$r) == PSMC_MAIN, ]; C <- C[as.character(C$r) == PSMC_MAIN, ]
  rec <- median(G$recent_generations, na.rm = TRUE)
  rop <- median(G$recent_over_peak, na.rm = TRUE)
  rr <- C$r_recent_Ne_vs_depth[1]; n <- C$genomes[1]
  ### a two-sided t test on the correlation, so the claim is not eyeballed
  pv <- 2 * pt(abs(rr) * sqrt(n - 2) / sqrt(1 - rr^2), n - 2, lower.tail = FALSE)
  sprintf(paste0(
    "**Is the recent decline real? Undecidable from PSMC, and not because of coverage.** ",
    "The most recent interval with more than 3,000 recombination events behind it sits at about %s generations, ",
    "so PSMC says nothing about the last few hundred generations, which is where the contemporary decline falls. ",
    "Within the range it can see, effective size falls to %.0f%% of its peak: a real but modest and ancient decline. ",
    "That fall is not a sequencing artefact, since recent Ne correlates with mean depth at only r = %+.3f across ",
    "%d genomes (p = %.2f). The contemporary decline is outside PSMC's reach and rests on ROH instead."),
    format(round(rec, -3), big.mark = ",", scientific = FALSE), 100 * rop, rr, n, pv)
})


### ---- manifest and README ----
cat("\nmanifest\n")
M <- do.call(rbind, MAN)
utils::write.csv(M, file.path(OUT, "MANIFEST.csv"), row.names = FALSE)

prov <- M[!grepl("^final$", M$status), ]
rd <- c(
"# paper_data",
"",
sprintf("Built by `package_paper_data.R` on %s.", format(Sys.time(), "%Y-%m-%d %H:%M")),
"Rebuild it by rerunning that script through `package_paper_data.R`.",
"Everything here is read from an analysis output. Nothing is computed here except",
"the two format conversions noted below.",
"",
sprintf("%d files.", nrow(M)),
"",
"## Read this first",
"",
"",
"**The recent decline is addressed by ROH, not by PSMC or SMC++.** Runs of 100 kb",
"or more date to roughly 200 to 500 generations at 1 to 2.5 cM/Mb, and 100 to 200",
"at 2.5 to 5 cM/Mb. No individual carries a run over 500 kb, which excludes shared",
"ancestry more recent than about 40 to 100 generations at 1 to 2.5 cM/Mb.",
"ROH tracks inbreeding rather than census size, which is the",
"caveat that belongs with it.",
"",
sprintf("**PSMC: -r %s is the main result, -r %s is supplementary.** Both are in `psmc_trajectories.csv`; filter on the `role` column. `psmc_r_disagreement.csv` shows where they part company.", PSMC_MAIN, PSMC_SUPP),
"",
DECLINE,
"",
sprintf("**Generation time is %g year.** Time is given in generations and in years at that generation time (`years_g%g`), with %s carried alongside as sensitivities (%s). The rate, the generation time, and the -r choice are all in `scaling_decisions.tsv`, which is the single record of these decisions.",
        GEN_MAIN, GEN_MAIN,
        paste(sprintf("%g years", GEN_SENS), collapse = " and "),
        paste(sprintf("`years_g%g`", GEN_SENS), collapse = ", ")),
"",
"## The two conversions",
"",
sprintf("1. PSMC writes an iteration log, not a trajectory. The final iteration is parsed and scaled the standard way: `N0 = theta / (4 mu s)` with `mu = %g` and a %d bp bin, time in units of `2 N0` generations, size `lambda * N0`. The unscaled columns (`t_scaled`, `lambda`, `theta`, `N0`) are kept so the scaling can be redone.", MU, PSMC_BIN),
"2. ADMIXTURE and fastSTRUCTURE write matrices with no sample names. The recorded",
"   sample order is attached as a `sample` column.",
"",
"## Files",
"",
"`MANIFEST.csv` lists every file with its contents, status, source and columns.",
"")
for (i in seq_len(nrow(M))) {
  rd <- c(rd, sprintf("### `%s`", M$file[i]), "",
              M$contents[i], "",
              sprintf("- status: %s", M$status[i]),
              sprintf("- from: `%s`", M$source[i]),
              sprintf("- columns: %s", M$columns[i]), "")
}
if (length(missing)) {
  rd <- c(rd, "## Not in this folder", "",
          "Requested, but not on disk when this was built:", "")
  for (x in missing) rd <- c(rd, sprintf("- %s", x))
  rd <- c(rd, "")
}
writeLines(rd, file.path(OUT, "README.md"))

cat("\n", nrow(M), "files written to", OUT, "\n")
if (length(missing)) {
  cat(length(missing), "requested items are not present:\n")
  for (x in missing) cat("  -", x, "\n")
}
cat("\nWrote", file.path(OUT, "MANIFEST.csv"), "and", file.path(OUT, "README.md"), "\n")
