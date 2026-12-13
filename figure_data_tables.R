# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# figure_data_tables.R. Collects what the figure scripts read into one
# folder, $OUT_DIR/figure_tables/, as plain CSV and TSV, with a manifest and a
# README that trace each file to the analysis output it came from.
#
# Inputs:  $METADATA, inputs/sample_list_quino.txt,
#          inputs/scaling_decisions.tsv, inputs/chromosomes.txt,
#          ${REFERENCE}.fai, and analysis outputs under $OUT_DIR: figure_data/,
#          admixture/, fastSTRUCTURE/, roh/, supplementary/, GEA/, pixy/,
#          locality_pair_offset/, and translocation_offset/
# Outputs: $OUT_DIR/figure_tables/ (the figure tables, MANIFEST.csv, and
#          README.md)
# Usage:   Rscript figure_data_tables.R

### The folder holds what the figures read, and nothing else: every file is
### an input to a figure script, plus the manifest and README that describe
### them. An analysis output that no figure reads stays where the analysis
### wrote it, so the folder is a figure's dependency list.
###
### Each file can be traced to the analysis output it came from, and
### rerunning this script after any upstream step rebuilds the whole folder.
###
### It does not compute results. Every value is read from an analysis output,
### apart from unit conversions (run length in kb, PSMC times in years) and a
### flag for whether each PSMC fit ran every EM iteration. The one format
### conversion is for ADMIXTURE and fastSTRUCTURE, which write bare matrices
### with no sample names, so the recorded sample order is attached. PSMC
### trajectories are parsed and scaled by psmc_trajectories_and_diagnostics.py
### and read here as tables.
###
### Missing inputs are not fatal, so one absent analysis does not stop the rest
### of the folder from being built. Anything absent is recorded as missing in
### the manifest and in the README.
###
### Sources in the manifest and README are given relative to $OUT_DIR, or to
### the repository folder for files in inputs/.

suppressPackageStartupMessages({ library(stats) })
script_dir <- function() {
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else getwd()
}
REPO      <- script_dir()
DATA_DIR  <- Sys.getenv("DATA_DIR", file.path(REPO, "data"))
OUT_DIR   <- Sys.getenv("OUT_DIR",  file.path(REPO, "results"))
METADATA  <- Sys.getenv("METADATA",  file.path(DATA_DIR, "sample_metadata.csv"))
REFERENCE <- Sys.getenv("REFERENCE", file.path(DATA_DIR, "reference", "ilEupEdit1.0.hap1.fna"))
INPUT_DIR <- file.path(REPO, "inputs")
OUT       <- file.path(OUT_DIR, "figure_tables")

### The scaling decisions (the mutation rate, the generation time, and the
### choice of -r) are recorded in one file, inputs/scaling_decisions.tsv,
### rather than repeated in each script that needs them. They are read from
### there and copied into this folder, so the values used to label a figure
### are stored with its data.
DEC <- read.delim(file.path(INPUT_DIR, "scaling_decisions.tsv"))
getdec <- function(par, role = "main") {
  v <- DEC$value[DEC$parameter == par & DEC$role == role]
  if (!length(v)) stop("scaling_decisions.tsv has no ", role, " value for ", par)
  as.numeric(v[1])
}
MU       <- getdec("mutation_rate_per_base_per_generation")
PSMC_BIN <- getdec("psmcfa_bin_bp")
GEN_MAIN <- getdec("generation_time_years")
### the sensitivity generation time
GEN_SENS <- as.numeric(DEC$value[DEC$parameter == "generation_time_years" &
                                 DEC$role == "sensitivity"])
if (!length(GEN_SENS)) stop("no sensitivity generation time in scaling_decisions.tsv")
PSMC_MAIN <- as.character(getdec("psmc_r"))
PSMC_SUPP <- as.character(getdec("psmc_r", "supplementary"))

dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

### Manifest helpers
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
### The source is recorded relative to OUT_DIR (or to the repository folder),
### as the tables built by emit() record theirs.
rel_source <- function(p) {
  for (root in c(OUT_DIR, REPO))
    if (startsWith(p, paste0(root, "/"))) return(substring(p, nchar(root) + 2))
  p
}
copy_verbatim <- function(src, name, what, status, columns) {
  file.copy(src, file.path(OUT, name), overwrite = TRUE)
  note(name, what, status, rel_source(src), columns)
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

### 1. Metadata, which every other table joins to
cat("metadata\n")
meta_src <- METADATA
meta <- read.csv(meta_src, check.names = FALSE, fileEncoding = "UTF-8-BOM")
names(meta) <- trimws(names(meta))
### written by individual_summary_table.py
per_ind <- read.delim(file.path(OUT_DIR, "figure_data/individual_summary.tsv"))
keep <- readLines(file.path(INPUT_DIR, "sample_list_quino.txt"))
keep <- trimws(keep[nzchar(trimws(keep))])

### The metadata carries every sequenced individual. The merge below keeps only
### the individuals in the per-individual table, and their number must match
### the keep list.
scol <- names(meta)[grepl("^(sample|ID|sample_?ID)$", names(meta), ignore.case = TRUE)][1]
if (is.na(scol)) scol <- names(meta)[1]
meta$sample <- trimws(as.character(meta[[scol]]))
### Both tables carry location_ID. Merging without resolving it produces
### location_ID.x and location_ID.y, and the figure scripts test for a plain
### location_ID and silently fall back when it is absent, so the duplicate is
### dropped here after confirming the two sides agree.
shared <- intersect(names(per_ind), names(meta))
shared <- setdiff(shared, "sample")
if (length(shared)) {
  chk <- merge(per_ind[, c("sample", shared)], meta[, c("sample", shared)],
               by = "sample", all.x = TRUE)
  for (cn in shared) {
    a1 <- trimws(as.character(chk[[paste0(cn, ".x")]]))
    a2 <- trimws(as.character(chk[[paste0(cn, ".y")]]))
    bad <- which(!is.na(a2) & a1 != a2)
    if (length(bad))
      stop("the per-individual table and the metadata disagree on ", cn,
           " for ", length(bad), " individuals, starting with ", chk$sample[bad[1]])
  }
  cat("  per-individual table and metadata agree on:", paste(shared, collapse = ", "), "\n")
}
m <- merge(per_ind, meta[, setdiff(names(meta), c("sample_dup", shared))],
           by = "sample", all.x = TRUE)
if (any(grepl("\\.(x|y)$", names(m)))) stop("the merge still duplicated a column")
m <- m[order(m$sample), ]
stopifnot(nrow(m) == length(keep))
emit(m, "metadata_individuals.csv",
     "one row per individual: locality, county, elevation group, elevation, depth, callable fraction, heterozygosity, F_ROH (runs of at least 100 kb and quality at least 30 over the analyzed autosomes, as in Figure 2d), F_ROH_all_runs (runs of every length over the callable span), plus the metadata columns",
     "final", "figure_data/individual_summary.tsv (individual_summary_table.py) joined to the metadata CSV",
     paste(names(m), collapse = "; "))

### 2. Structure
cat("\nstructure\n")

### ADMIXTURE: bare matrices, sample order held separately
ord <- have(OUT_DIR, "admixture/sample_order.txt")
if (!is.na(ord)) {
  so <- trimws(readLines(ord)); so <- so[nzchar(so)]
  got <- c()
  for (K in 1:6) {
    q <- have(OUT_DIR, sprintf("admixture/quino.K%d.Q", K))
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

f <- have(OUT_DIR, "admixture/cv_error.tsv")
if (!is.na(f)) {
  x <- read.delim(f)
  emit(x, "admixture_cv_error.csv", "ADMIXTURE cross-validation error by K", "final",
       "admixture/cv_error.tsv", paste(names(x), collapse = "; "))
} else skip("admixture_cv_error.csv", "cv_error.tsv not found")

### fastSTRUCTURE ancestry proportions from replicate 1, with chooseK across
### replicates
fs_ord <- have(OUT_DIR, "fastSTRUCTURE/sample_order.txt")
if (!is.na(fs_ord)) {
  so <- trimws(readLines(fs_ord)); so <- so[nzchar(so)]
  for (K in 1:6) {
    q <- have(OUT_DIR, sprintf("fastSTRUCTURE/replicate_1/quino.%d.meanQ", K))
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

f <- have(OUT_DIR, "fastSTRUCTURE/chooseK_summary.tsv")
if (!is.na(f)) {
  x <- read.delim(f)
  emit(x, "faststructure_chooseK.csv", "fastSTRUCTURE chooseK across replicates", "final",
       "fastSTRUCTURE/chooseK_summary.tsv", paste(names(x), collapse = "; "))
} else skip("faststructure_chooseK.csv", "chooseK_summary.tsv not found")

### 3. Diversity
cat("\ndiversity\n")
f <- have(OUT_DIR, "figure_data/group_stats.tsv")
if (!is.na(f)) {
  x <- read.delim(f)
  emit(x, "diversity_by_group.csv",
       "nucleotide diversity and Tajima's D by group with 95% block-bootstrap intervals; equal_n marks the Riverside Low estimate at the High group's sample size, averaged over subsamples",
       "final", "figure_data/group_stats.tsv (tajima_d_block_bootstrap.py)", paste(names(x), collapse = "; "))
} else skip("diversity_by_group.csv", "tajima_d_block_bootstrap.py has not been run")

### 4. Variant sharing
cat("\nvariant sharing\n")
for (nm in c("variant_sharing.csv", "variant_sharing_direction.csv")) {
  f <- have(OUT_DIR, "figure_data", nm)
  if (is.na(f)) { skip(nm, "not found"); next }
  copy_verbatim(f, nm,
       if (grepl("direction", nm))
         "proportion of draws in which High holds more private sites than Low, by scheme"
       else
         "sites polymorphic within each group over one fixed site set, by comparison and subsampling scheme",
       "final", paste(names(read.csv(f, nrows = 1)), collapse = "; "))
}

### 5. Runs of homozygosity
cat("\nruns of homozygosity\n")
rf <- Sys.glob(file.path(OUT_DIR, "roh/*.masked.txt"))
if (length(rf)) {
  all <- list()
  for (f in rf) {
    x <- try(read.delim(f, header = FALSE, comment.char = "#"), silent = TRUE)
    if (inherits(x, "try-error") || !nrow(x)) next
    ### bcftools roh RG lines: RG, sample, chromosome, start, end, length,
    ### markers, and quality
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
    emit(R, "roh_runs.csv", "every run of homozygosity bcftools roh called from genotype likelihoods (the main analysis) in the masked analysis, one row per run, before any quality cutoff; quality is bcftools' phred-scaled run quality, and the figure scripts keep runs at or above MINQUAL",
         "final", "roh/*.masked.txt (runs_of_homozygosity.sh)", paste(names(R), collapse = "; "))
  } else skip("roh_runs.csv", "no RG records parsed from the ROH files")
} else skip("roh_runs.csv", "no ROH files found")

### 6. Demography
cat("\ndemography\n")
### PSMC is parsed by psmc_trajectories_and_diagnostics.py. Its tables are
### read here, so there is one parser: the choice of the final EM block and the
### meaning of each RS field are analysis decisions.
pint <- have(OUT_DIR, "supplementary/psmc_intervals.tsv")
pper <- have(OUT_DIR, "supplementary/psmc_individual_summary.tsv")
pkept <- have(OUT_DIR, "supplementary/psmc_kept_intervals.tsv")
if (!is.na(pint) && !is.na(pper) && !is.na(pkept)) {
  P <- read.delim(pint)
  S <- read.delim(pper)
  names(P)[names(P) == "lambda_"] <- "lambda"

  ### Keep only the -r settings that cover every individual, so that no figure
  ### puts a partial series beside a complete one and compares different
  ### samples.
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

  ### Which -r is the main result is a decision, so it is carried in the table
  ### itself.
  P$role <- ifelse(as.character(P$r) == PSMC_MAIN, "main",
            ifelse(as.character(P$r) == PSMC_SUPP, "supplementary", "other"))
  S$role <- ifelse(as.character(S$r) == PSMC_MAIN, "main",
            ifelse(as.character(S$r) == PSMC_SUPP, "supplementary", "other"))
  ### Years as well as generations, at both generation times, so a trajectory
  ### can be labeled without redoing the arithmetic.
  P[[paste0("years_g", GEN_MAIN)]] <- P$generations * GEN_MAIN
  for (g in GEN_SENS) P[[paste0("years_g", g)]] <- P$generations * g
  ycols <- paste0("years_g", c(GEN_MAIN, GEN_SENS))
  P <- P[, c("sample", "r", "role", "k", "t_scaled", "lambda", "recomb",
             "generations", ycols, "Ne")]
  P <- P[order(P$role != "main", P$sample, P$r, P$k), ]
  emit(P, "psmc_trajectories.csv",
       sprintf("PSMC trajectories scaled with mu = %g and a %d bp bin. -r %s is the main result, -r %s supplementary; filter on role. recomb is the expected number of recombination events in each interval, read from the RS line, which is what the kept range is set from.",
               MU, PSMC_BIN, PSMC_MAIN, PSMC_SUPP),
       "final", "supplementary/psmc_intervals.tsv (psmc_trajectories_and_diagnostics.py)",
       sprintf("sample; r; role; k (interval index); t_scaled (2 N0 units); lambda (relative size); recomb (expected recombination events in the interval); generations; %s; Ne",
               paste(sprintf("years_g%g (generation time %g y)", c(GEN_MAIN, GEN_SENS), c(GEN_MAIN, GEN_SENS)), collapse = "; ")))
  cat(sprintf("     %d individuals, r settings: %s\n",
              length(unique(P$sample)), paste(sort(unique(P$r)), collapse = ", ")))

  S <- S[order(S$role != "main", S$sample, S$r), ]
  ### PSMC has no convergence flag of its own. What can be checked is whether
  ### the run did every EM iteration it was asked for; a run that stopped short
  ### was cut off rather than converged.
  S$converged <- S$em_iterations == S$em_requested
  emit(S, "psmc_fitted.csv",
       "fitted PSMC parameters, one row per individual per -r. theta_rho_ratio is the fitted ratio; the -r flag is only a starting value.",
       "final", "supplementary/psmc_individual_summary.tsv (psmc_trajectories_and_diagnostics.py)", paste(names(S), collapse = "; "))

  K <- read.delim(pkept)
  K <- K[!K$r %in% as.numeric(drop), , drop = FALSE]
  emit(K, "psmc_kept_intervals.csv",
       "the PSMC intervals kept for plotting, per -r: the first and last k, the event threshold every genome must clear in every interval of a kept parameter block, and the fewest events inside and just before the range",
       "final", "supplementary/psmc_kept_intervals.tsv (psmc_trajectories_and_diagnostics.py)", paste(names(K), collapse = "; "))

} else skip("psmc_trajectories.csv", "psmc_trajectories_and_diagnostics.py has not been run; its tables in supplementary/ are absent")

### 7. Genotype-environment association
cat("\ngenotype-environment association\n")
gf <- have(OUT_DIR, "GEA/quino_gea.rds")
if (!is.na(gf)) {
  g <- readRDS(gf)
  ss <- as.data.frame(g$site_scores); ss <- data.frame(sample = g$samples, ss, check.names = FALSE)
  emit(ss, "gea_rda_site_scores.csv", "RDA site scores, one row per individual", "final",
       "GEA/quino_gea.rds", paste(names(ss), collapse = "; "))
  bp <- as.data.frame(g$bp_scores); bp <- data.frame(variable = rownames(g$bp_scores), bp, check.names = FALSE)
  emit(bp, "gea_rda_biplot_scores.csv", "RDA biplot scores, one row per environmental variable", "final",
       "GEA/quino_gea.rds", paste(names(bp), collapse = "; "))
} else skip("gea_rda_*.csv", "GEA/quino_gea.rds not found")

### LFMM diagnostics, from lfmm_diagnostics_and_thresholds.R. The p-value
### histograms and QQ plots are drawn from these, since a list of significant
### loci does not hold the full p-value distribution a diagnostic plot needs.
for (nm in c("lfmm_pvalue_histograms", "lfmm_qq_points", "lfmm_gif_table")) {
  f <- have(OUT_DIR, "supplementary", paste0(nm, ".csv"))
  if (is.na(f)) { skip(paste0(nm, ".csv"), "lfmm_diagnostics_and_thresholds.R has not been run"); next }
  copy_verbatim(f, paste0(nm, ".csv"),
    switch(nm,
      lfmm_pvalue_histograms = "counts of LFMM2 p-values in 100 equal bins from 0 to 1, per analysis, on both the genomic-control-adjusted and the unadjusted scale",
      lfmm_qq_points = "expected and observed -log10 p at up to 5,000 ranks thinned evenly in log space, so a QQ plot can be drawn without every locus",
      lfmm_gif_table = "every LFMM2 analysis with its genomic inflation factor, loci tested, loci significant at FDR 0.05, and the p-value threshold to draw the FDR line at"),
    "final", paste(names(read.csv(f, nrows = 1)), collapse = "; "))
}
### Every tested locus, compressed, so a Manhattan plot can be drawn from the
### whole call set. Copied verbatim because it is already a finished
### compressed table.
f <- have(OUT_DIR, "figure_data/lfmm_pvalues_all.csv.gz")
if (!is.na(f)) {
  copy_verbatim(f, "lfmm_pvalues_all.csv.gz",
    "every tested locus for all nine LFMM analyses, gzip compressed: analysis, predictor, chromosome, position, p, adjusted p, and a significance flag at FDR 0.05. P-values carry six significant digits.",
    "final", "analysis; predictor; chromosome; position; p; p_adjusted; significant")
  f2 <- have(OUT_DIR, "figure_data/lfmm_pvalues_all_settings.tsv")
  if (!is.na(f2))
    copy_verbatim(f2, "lfmm_pvalues_all_settings.tsv",
      "row count, part count, precision, and the adjustment rule for lfmm_pvalues_all.csv.gz",
      "final", "quantity; value")
} else skip("lfmm_pvalues_all.csv.gz", "lfmm_all_loci_table.R has not been run")
### The thinned table, for a Manhattan plot drawn as a vector figure.
f <- have(OUT_DIR, "figure_data", "lfmm_pvalues_thinned.csv")
if (!is.na(f)) {
  copy_verbatim(f, "lfmm_pvalues_thinned.csv",
    "a shared background of loci drawn one per equal-width genomic bin, plus every locus significant at FDR 0.05, for each LFMM analysis, with p on both the genomic-control-adjusted and the unadjusted scale",
    "final", paste(names(read.csv(f, nrows = 1)), collapse = "; "))
} else skip("lfmm_pvalues_thinned.csv", "lfmm_thinned_loci_table.R has not been run")

### 8. Windowed pixy for the two comparisons
cat("\nwindowed pixy\n")
### The window files are written one per chromosome, so each statistic is
### stitched back together here. The chromosome column inside the files holds
### the accession, not the chrN label, so nothing depends on the file name.
COMPARISONS <- list(
  county         = "Riverside vs San Diego",
  riverside_elev = "Riverside High vs Riverside Low")
for (g in names(COMPARISONS)) {
  for (w in c("10kb", "20kb")) {
    d <- file.path(OUT_DIR, "pixy", paste0(g, "_", w))
    if (!dir.exists(d)) {
      skip(sprintf("pixy_%s_%s_*.csv", g, w), "grouping not run at this window size"); next
    }
    for (stat in c("dxy", "fst", "pi")) {
      fs <- Sys.glob(file.path(d, paste0("*_", stat, ".txt")))
      if (!length(fs)) { skip(sprintf("pixy_%s_%s_%s.csv", g, w, stat), "no files"); next }
      X <- do.call(rbind, lapply(fs, read.delim))
      ### sort by accession then position, independent of file order
      pos <- if ("window_pos_1" %in% names(X)) X$window_pos_1 else 0
      X <- X[order(X$chromosome, pos), ]
      emit(X, sprintf("pixy_%s_%s_%s.csv", g, w, stat),
           sprintf("per-window %s, %s, %s windows", toupper(stat), COMPARISONS[[g]], w),
           "final", sprintf("pixy/%s_%s/*_%s.txt (pixy_diversity_divergence.sh)", g, w, stat),
           paste(names(X), collapse = "; "))
    }
  }
}

### 9. Scaffold key
fai <- paste0(REFERENCE, ".fai")
chl <- file.path(INPUT_DIR, "chromosomes.txt")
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
  ### Mark the scaffolds the analysis used, so a figure does not plot the
  ### unplaced scaffolds alongside the autosomes. chrZ carries a label but is
  ### not genotyped, so it is marked as not analyzed. Without the chromosome
  ### map the column cannot be filled, and the table is reported as missing.
  if (is.null(f$chr_label)) {
    skip("scaffold_key.csv", paste("chromosome map not found at", chl))
  } else {
    f$analyzed <- !is.na(f$chr_label) & !grepl("^chrZ$", f$chr_label, ignore.case = TRUE)
    emit(f, "scaffold_key.csv",
         "every scaffold in the reference: accession, length, rank by length, the chrN label where it has one, and whether the analysis used it",
         "final", "the reference index (REFERENCE.fai) with inputs/chromosomes.txt",
         paste(names(f), collapse = "; "))
  }
} else skip("scaffold_key.csv", "reference index not found")

### 10. Genomic offsets
### The pairwise locality offsets from genomic_offset_locality_pairs.R, with
### the note that explains their scaling, since a distance read off the raw
### ordination coordinates is not the offset.
for (nm in c("locality_pair_offsets.csv", "locality_pair_offset_README.md")) {
  f <- have(OUT_DIR, "locality_pair_offset", nm)
  if (is.na(f)) { skip(nm, "genomic_offset_locality_pairs.R has not been run"); next }
  copy_verbatim(f, nm,
    switch(nm,
      "locality_pair_offsets.csv" = "offset between every distinct pair of the 25 sampled localities, 300 rows, under both the conditioned and unconditioned models, with county, pair type, elevations, and standardized environmental distance",
      "locality_pair_offset_README.md" = "how the offsets in locality_pair_offsets.csv are weighted and scaled, and why the translocation sites and the sampled localities are separate rows"),
    "final", if (grepl("README", nm)) "free text"
             else paste(names(read.csv(f, nrows = 1)), collapse = "; "))
}

### The actual translocation pairs, from genomic_offset_translocations.R.
f <- have(OUT_DIR, "translocation_offset", "translocation_offset.csv")
if (is.na(f)) {
  skip("translocation_offset.csv", "genomic_offset_translocations.R has not been run")
} else {
  copy_verbatim(f, "translocation_offset.csv",
    "offset for each translocation pair under the unconditioned and PC-conditioned models, with its percentile among the distinct pairs of sampled localities and the standardized environmental distance, plus the climate-change offsets for the source localities",
    "final",
    paste(names(read.csv(f, nrows = 1)), collapse = "; "))
}

### 11. The scaling decisions, copied with the data
copy_verbatim(file.path(INPUT_DIR, "scaling_decisions.tsv"), "scaling_decisions.tsv",
  sprintf("the mutation rate, generation time, and PSMC -r choice used here: mu = %g, generation time %g year with %s years as the sensitivity, -r %s main and -r %s supplementary",
          MU, GEN_MAIN, paste(GEN_SENS, collapse = " and "), PSMC_MAIN, PSMC_SUPP),
  "final", "parameter; value; role; note")

### 12. Manifest and README
cat("\nmanifest\n")
M <- do.call(rbind, MAN)
utils::write.csv(M, file.path(OUT, "MANIFEST.csv"), row.names = FALSE)

rd <- c(
"# figure_tables",
"",
"Built by `figure_data_tables.R`; rerun it to rebuild this folder.",
"Everything here is read from an analysis output. Nothing is computed here except",
"unit conversions, a flag for whether each PSMC fit ran every EM iteration, and the format conversion noted below.",
"",
sprintf("%d files.", nrow(M)),
"",
"## Scaling decisions",
"",
sprintf("**PSMC: -r %s is the main result, -r %s is supplementary.** Both are in `psmc_trajectories.csv`; filter on the `role` column. The kept range for each is in `psmc_kept_intervals.csv`.", PSMC_MAIN, PSMC_SUPP),
"",
sprintf("**Generation time is %g year.** Time is given in generations and in years at that generation time (`years_g%g`), with %s carried alongside as the sensitivity (%s). The rate, the generation time, and the -r choice are all in `scaling_decisions.tsv`, which is the single record of these decisions.",
        GEN_MAIN, GEN_MAIN,
        paste(sprintf("%g years", GEN_SENS), collapse = " and "),
        paste(sprintf("`years_g%g`", GEN_SENS), collapse = ", ")),
"",
"## Format conversion and PSMC scaling",
"",
"ADMIXTURE and fastSTRUCTURE write matrices with no sample names. The recorded",
"sample order is attached as a `sample` column.",
"",
sprintf("PSMC trajectories come from psmc_trajectories_and_diagnostics.py, scaled as `N0 = theta / (4 mu s)` with `mu = %g` and a %d bp bin, time in units of `2 N0` generations, size `lambda * N0`. The unscaled values are kept so the scaling can be redone: `t_scaled` and `lambda` in `psmc_trajectories.csv`, and `theta` and `N0` in `psmc_fitted.csv`.", MU, PSMC_BIN),
"",
"## Files",
"",
"`MANIFEST.csv` lists every file with its contents, status, source, and columns.",
"Sources are given relative to the results folder (`OUT_DIR`), or to the repository folder for files in `inputs/`.",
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
