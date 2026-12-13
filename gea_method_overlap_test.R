# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# gea_method_overlap_test.R. Tests whether the overlap between the RDA
# outliers and the LFMM2 hits of the main association run is larger than
# expected by chance, with a hypergeometric test, and reports the expected
# overlap under two hit rates.
#
# Inputs:  $OUT_DIR/GEA/quino_gea.rds (from gea_rda_lfmm.R, run by
#          gea_rda_lfmm.sh)
# Outputs: $OUT_DIR/supplementary/gea_method_overlap.tsv
# Usage:   Rscript gea_method_overlap_test.R

### The two methods test different loci. LFMM2 tests the full filtered set,
### while the RDA is fitted on a pruned, thinned set, so the overlap is capped
### by the RDA's smaller number of loci. The null therefore uses the LFMM2 hit
### rate among the RDA's own loci, which can differ from the genome-wide rate
### because pruning and thinning remove hits that cluster in linkage blocks.
###
### The test is hypergeometric: of the n loci the RDA tested, h are LFMM2
### hits; the RDA picks o outliers; p is the probability of at least the
### observed number of shared loci if the outliers were a random draw of o
### from the n. The expected overlap under the genome-wide hit rate is also
### reported.
###
### Everything is read from the summary gea_rda_lfmm.R saves (loci,
### lfmm_hits, rda_loci, rda_outliers, and both).

script_dir <- function() {
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else getwd()
}
REPO    <- script_dir()
OUT_DIR <- Sys.getenv("OUT_DIR", file.path(REPO, "results"))
RDS <- file.path(OUT_DIR, "GEA", "quino_gea.rds")
OUT <- file.path(OUT_DIR, "supplementary")
if (!file.exists(RDS)) stop("missing ", RDS)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

g <- readRDS(RDS)
for (nm in c("loci", "lfmm_hits", "rda_loci", "rda_outliers", "both"))
  if (is.null(g[[nm]])) stop(RDS, " has no ", nm, "; LFMM2 results are required")

N   <- length(g$loci)                 # loci LFMM2 tested
K   <- length(g$lfmm_hits)            # LFMM2 hits
rl  <- g$rda_loci; n <- length(rl)    # loci the RDA tested
o   <- nrow(g$rda_outliers)           # RDA outliers
obs <- length(g$both)                 # loci found by both
h   <- sum(rl %in% g$lfmm_hits)       # LFMM2 hits among the RDA's loci
if (!all(g$both %in% rl) || !all(g$both %in% g$lfmm_hits))
  stop("the shared loci are not all in both sets")

e_genome <- o * K / N
e_rda    <- o * h / n
p_hyper  <- phyper(obs - 1, h, n - h, o, lower.tail = FALSE)

cat(sprintf("LFMM2 tested %s loci, %s hits (rate %.6f)\n",
            format(N, big.mark = ","), format(K, big.mark = ","), K / N))
cat(sprintf("RDA tested %s loci, %s outliers\n", format(n, big.mark = ","), format(o, big.mark = ",")))
cat(sprintf("LFMM2 hits among the RDA's loci: %d (rate %.6f)\n", h, h / n))
cat(sprintf("shared loci observed: %d\n", obs))
cat(sprintf("  expected using the genome-wide hit rate: %.2f (%.1f-fold)\n", e_genome, obs / e_genome))
cat(sprintf("  expected using the rate among RDA loci:  %.2f (%.1f-fold)\n", e_rda, obs / e_rda))
cat(sprintf("  hypergeometric p for an overlap of at least %d: %.3g\n", obs, p_hyper))

out <- file.path(OUT, "gea_method_overlap.tsv")
write.table(data.frame(
  quantity = c("lfmm_tested", "lfmm_hits", "rda_tested", "rda_outliers", "lfmm_hits_among_rda_loci",
               "shared_observed", "expected_genome_rate", "fold_genome_rate",
               "expected_rda_rate", "fold_rda_rate", "hypergeometric_p"),
  value = c(N, K, n, o, h, obs, round(e_genome, 3), round(obs / e_genome, 2),
            round(e_rda, 3), round(obs / e_rda, 2), signif(p_hyper, 3))),
  out, sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nWrote", out, "\n")
