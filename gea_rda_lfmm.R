### Author: Zachary G. MacDonald (zmacdona@ucr.edu)
### Claude (Anthropic) was used to standardize and format this script.

###  gea_rda_lfmm.R. Genotype-environment association: RDA and LFMM2.
### RDA     ordination of genotypes constrained by environment. Multivariate,
###         so it finds loci responding to combinations of predictors, and it
###         is conditioned on genotype PCs so neutral structure that covaries
###         with environment is not read as selection.
### LFMM2   latent factor mixed model. Better powered for individual loci, and
###         controls structure with latent factors rather than explicit
###         covariates, so the two methods fail in different ways and their
###         intersection is the conservative answer.
### ------------------------------------------------------------------
### FOUR THINGS THAT ARE EASY TO GET WRONG HERE, AND HOW EACH IS HANDLED
### 1. THE OUTLIER CORRELATIONS MUST USE THE RDA MATRIX. `outl` indexes the
###    columns of the thinned, pruned RDA matrix Xp_i, so the correlations are
###    computed as cor(Xp_i[, outl], ei). Indexing the imputed LFMM matrix
###    Xi_i instead would reach different loci in a different order, and every
###    predictor assigned to an outlier would be the predictor of an unrelated
###    locus.
### 2. THE OVERLAP BETWEEN METHODS MUST USE MATCHING NAMES. It is
###    intersect(colnames(Xp_i)[outl], loci[hits]): the RDA outliers named
###    from the RDA matrix, the LFMM hits named from `loci`. Naming both from
###    `loci` would name the RDA outliers by position in the wrong matrix.
### 3. THE GENOMIC INFLATION FACTOR IS TAKEN FROM THE TEST, NOT RECOMPUTED.
###    lfmm2.test calibrates its p-values by default, so recomputing inflation
###    from them would measure the calibration rather than the data, and with
###    full = TRUE the test has as many degrees of freedom as there are
###    predictors, not one, so qchisq(p, df = 1) would be the wrong
###    distribution. lfmm2.test returns the factor it used, so tst$gif is
###    reported.
### 4. LFMM2 RUNS ON THE FILTERED SET. It is given the MAF 0.05, 10%
###    missingness set that the wrapper builds, not the full imputed matrix,
###    which is what the methods describe and what keeps the run tractable.
### ------------------------------------------------------------------
### Usage: Rscript gea_rda_lfmm.R BED_PREFIX PRUNED_PREFIX META_CSV KEEP_FILE OUT_DIR

suppressPackageStartupMessages({
  library(vegan); library(LEA); library(terra); library(data.table); library(genio)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5) stop("usage: gea_rda_lfmm.R BED_PREFIX PRUNED_PREFIX META_CSV KEEP_FILE OUT_DIR [PRED_TIF]")
BED_PREFIX <- args[1]; PRUNED_PREFIX <- args[2]; META_CSV <- args[3]
KEEP_FILE  <- args[4]; GEA_DIR <- args[5]
PRED <- if (length(args) >= 6) args[6] else
  file.path(Sys.getenv("SDM_DIR", "../sdm"), "ccgp/predictors/final_predictors/climatena_300m_reduced.tif")

### Seven predictors: five climate, greenness, and the topographic term most
### likely to matter for a butterfly whose larvae depend on insolation.
USE <- c(continentality = "Normal_1991_2020_TD",
         temp_winter    = "Normal_1991_2020_Tave_wt",
         temp_summer    = "Normal_1991_2020_Tave_sm",
         precip_winter  = "Normal_1991_2020_PPT_wt",
         precip_summer  = "Normal_1991_2020_PPT_sm",
         EVI_median     = "EVI",
         heatload       = "heatload_unmasked")

N_PC     <- as.integer(Sys.getenv("N_PC", "3"))        # genotype PCs conditioned on
THIN_BP  <- as.integer(Sys.getenv("THIN_BP", "6000"))  # one RDA locus per this many bp
RDA_SD   <- as.numeric(Sys.getenv("RDA_SD", "3"))      # loading threshold, SDs from the mean
LFMM_FDR <- as.numeric(Sys.getenv("LFMM_FDR", "0.05"))
N_PERM   <- as.integer(Sys.getenv("N_PERM", "999"))
LFMM_BLOCK <- as.integer(Sys.getenv("LFMM_BLOCK", "500000"))  # loci per LFMM2 test block
### The ordination always runs. The latent factor model is the expensive half,
### so it can be switched off when only the ordination needs repeating, for
### instance to recover the fitted models that the offset scripts read.
RUN_LFMM <- Sys.getenv("RUN_LFMM", "1") == "1"
### Optional extras, all off by default.
LFMM_BYVAR  <- Sys.getenv("LFMM_BYVAR", "0") == "1"   # which predictor drives each locus
LFMM_UNCOND <- Sys.getenv("LFMM_UNCOND", "0") == "1"  # the same test with no latent factors
RDA_COUNTY  <- Sys.getenv("RDA_COUNTY", "0") == "1"   # condition the RDA on county, not PCs
LFMM_K_SWEEP <- Sys.getenv("LFMM_K_SWEEP", "")        # e.g. "1 2 3 4 5"
set.seed(as.integer(Sys.getenv("SEED", "1")))

dir.create(GEA_DIR, showWarnings = FALSE, recursive = TRUE)
stopifnot(file.exists(paste0(BED_PREFIX, ".bed")), file.exists(paste0(PRUNED_PREFIX, ".bed")))

### GENOTYPES. The MAF and missingness filtered set, built by the wrapper.

d <- read_plink(BED_PREFIX)
X <- t(d$X)
cat("loaded:", nrow(X), "individuals x", ncol(X), "loci\n")

keep_ind <- readLines(KEEP_FILE)
keep_ind <- keep_ind[nzchar(keep_ind)]
if (!all(rownames(X) %in% keep_ind))
  stop("the fileset holds individuals that are not in the keep list")
if (!setequal(rownames(X), keep_ind))
  stop(sprintf("fileset has %d individuals, keep list %d", nrow(X), length(keep_ind)))
cat("individuals match the keep list\n")

miss_locus <- colMeans(is.na(X))
cat("mean missingness per locus:", round(mean(miss_locus), 4), "\n")
### RDA and LFMM2 cannot take missing genotypes; the locus mean is the
### standard fill and carries little bias at this missingness.
X_imp <- X
for (j in which(miss_locus > 0)) X_imp[is.na(X_imp[, j]), j] <- mean(X_imp[, j], na.rm = TRUE)
cat("imputed", sum(is.na(X)), "calls (", round(100 * sum(is.na(X)) / length(X), 3), "%)\n")

### METADATA AND ENVIRONMENT

meta <- read.csv(META_CSV, stringsAsFactors = FALSE)
meta$sample <- trimws(meta$sample)
meta <- meta[match(rownames(X), meta$sample), ]
stopifnot(identical(meta$sample, rownames(X)))

stopifnot(file.exists(PRED))
env_stack <- rast(PRED)[[USE]]
names(env_stack) <- names(USE)
cat("\npredictors:", paste(names(env_stack), collapse = ", "), "\n")

pts <- terra::project(vect(meta, geom = c("lon", "lat"), crs = "EPSG:4326", keepgeom = TRUE),
                      crs(env_stack))
env <- terra::extract(env_stack, pts)[, -1]
rownames(env) <- meta$sample

if (any(!complete.cases(env))) {
  cat("\ndropping individuals with missing environmental data:\n")
  print(meta$sample[!complete.cases(env)])
  ok <- complete.cases(env)
  env <- env[ok, ]; X <- X[ok, ]; X_imp <- X_imp[ok, ]; meta <- meta[ok, ]
}
env_z <- as.data.frame(scale(env))
cat("\ncorrelations among predictors:\n"); print(round(cor(env_z), 2))
write.csv(data.frame(sample = meta$sample, meta[, c("location_ID", "lat", "lon")], env),
          file.path(GEA_DIR, "environment_extracted.csv"), row.names = FALSE)

### STRUCTURE COVARIATES, from the LD-pruned set

dp <- read_plink(PRUNED_PREFIX)
Xp <- t(dp$X)[rownames(X), , drop = FALSE]

### The RDA uses complete cases; the PCs use imputed genotypes, since dropping
### loci there would discard information the covariates need.
Xp_cc <- Xp[, colSums(is.na(Xp)) == 0, drop = FALSE]
cat("pruned loci with no missing genotype:", ncol(Xp_cc), "\n")

cm <- colMeans(Xp, na.rm = TRUE)
na_idx <- which(is.na(Xp), arr.ind = TRUE)
if (nrow(na_idx)) Xp[na_idx] <- cm[na_idx[, 2]]
Xp <- Xp[, apply(Xp, 2, var) > 0, drop = FALSE]
cat("pruned loci for PCA:", ncol(Xp), "\n")
pc <- prcomp(Xp, center = TRUE, scale. = FALSE)
cat("\nvariance explained by leading PCs (%):\n")
print(round(100 * summary(pc)$importance[2, seq_len(min(6, ncol(pc$x)))], 2))

PCs <- as.data.frame(pc$x[, seq_len(N_PC), drop = FALSE])
names(PCs) <- paste0("PC", seq_len(N_PC))
cat("\ncorrelation of PCs with predictors:\n"); print(round(cor(PCs, env_z), 2))
cat("Strong correlations mean structure and environment are hard to separate,\n")
cat("and the partial RDA will remove much of the signal.\n")
saveRDS(list(pc_var = summary(pc)$importance[2, seq_len(min(10, ncol(pc$x)))],
             PCs = PCs, samples = rownames(X)), file.path(GEA_DIR, "genotype_pcs.rds"))

### ANALYSIS

run_gea <- function(idx, tag) {
  cat("\n########################################\n")
  cat("### ", tag, ": ", length(idx), " individuals\n", sep = "")
  cat("########################################\n")

  Xi_i <- X_imp[idx, , drop = FALSE]
  ei   <- env_z[idx, , drop = FALSE]
  pci  <- PCs[idx, , drop = FALSE]

  ### Loci monomorphic within this subset carry no information
  keep <- apply(Xi_i, 2, function(v) var(v) > 0)
  Xi_i <- Xi_i[, keep, drop = FALSE]
  loci <- colnames(Xi_i)
  cat("loci retained for LFMM2:", length(loci), "\n")

  ### The RDA is fit on the LD-pruned set: vegan is not built for millions of
  ### loci, and the environmental axes are a genome-wide property the pruned
  ### set describes equally well. LFMM2 stays on the filtered set above, since
  ### it tests each locus individually.
  Xp_i <- Xp_cc[idx, , drop = FALSE]
  Xp_i <- Xp_i[, apply(Xp_i, 2, function(v) var(v) > 0), drop = FALSE]
  cat("pruned loci available:", ncol(Xp_i), "\n")

  ### Thinning to one locus per THIN_BP spreads markers evenly rather than
  ### clumping them where density is high, which a random subsample would do.
  bim <- dp$bim[match(colnames(Xp_i), dp$bim$id), c("chr", "pos")]
  ord <- order(bim$chr, bim$pos)
  keep_thin <- logical(nrow(bim))
  last_chr <- NA; last_pos <- -Inf
  for (k in ord) {
    if (!identical(bim$chr[k], last_chr) || bim$pos[k] - last_pos >= THIN_BP) {
      keep_thin[k] <- TRUE; last_chr <- bim$chr[k]; last_pos <- bim$pos[k]
    }
  }
  Xp_thin <- Xp_i[, keep_thin, drop = FALSE]
  cat("after thinning to one per", THIN_BP, "bp:", ncol(Xp_thin), "loci\n")

  cat("\n--- effect of thinning on the fit ---\n")
  r_all  <- RsquareAdj(rda(Xp_i    ~ ., data = ei))$adj.r.squared
  r_thin <- RsquareAdj(rda(Xp_thin ~ ., data = ei))$adj.r.squared
  cat(sprintf("adjusted R2 on %d loci: %.5f\n", ncol(Xp_i),    r_all))
  cat(sprintf("adjusted R2 on %d loci: %.5f\n", ncol(Xp_thin), r_thin))
  Xp_i <- Xp_thin

  ### Re-standardised within the subset
  ei <- as.data.frame(scale(ei))

  ## Check the optional K sweep here rather than where it is used. It is used
  ## only at the very end, and a typo should not cost a whole run, nor be
  ## discovered after the main outputs have already been written.
  K_SWEEP_VALUES <- integer(0)
  if (nzchar(LFMM_K_SWEEP)) {
    K_SWEEP_VALUES <- suppressWarnings(as.integer(strsplit(trimws(LFMM_K_SWEEP), "\\s+")[[1]]))
    if (length(K_SWEEP_VALUES) == 0 || any(is.na(K_SWEEP_VALUES)) ||
        any(K_SWEEP_VALUES < 1) || any(K_SWEEP_VALUES >= nrow(ei)))
      stop("LFMM_K_SWEEP must be whole numbers from 1 to one less than the sample size (",
           nrow(ei) - 1, "), got: ", LFMM_K_SWEEP)
  }

  cat("\n--- RDA ---\n")
  rda_full <- rda(Xp_i ~ ., data = ei)
  print(RsquareAdj(rda_full))
  a_full <- anova.cca(rda_full, permutations = N_PERM)
  print(a_full)

  cat("\n--- partial RDA, conditioned on", N_PC, "genotype PCs ---\n")
  dat  <- cbind(ei, pci)
  form <- as.formula(paste("Xp_i ~", paste(names(ei), collapse = " + "),
                           "+ Condition(", paste(names(pci), collapse = " + "), ")"))
  rda_part <- rda(form, data = dat)
  print(RsquareAdj(rda_part))
  a_part <- anova.cca(rda_part, permutations = N_PERM)
  print(a_part)
  cat("\nby axis:\n");  a_axis <- anova.cca(rda_part, by = "axis", permutations = N_PERM, cutoff = 0.05); print(a_axis)
  cat("\nby term:\n");  a_term <- anova.cca(rda_part, by = "terms", permutations = N_PERM); print(a_term)

  ### Conditioning on county instead of on genotype principal components.
  ### The PCs and elevation lie along the same axis here, so conditioning on
  ### them removes much of the environmental signal along with the structure.
  ### County is a coarser control: it removes the one division the data
  ### actually show, and nothing else.
  if (RDA_COUNTY) {
    cty_file <- file.path("../outputs/pops/pop_county.txt")
    if (file.exists(cty_file)) {
      cm <- read.delim(cty_file, header = FALSE, col.names = c("s", "c"))
      cc <- factor(cm$c[match(rownames(Xi_i), cm$s)])
      if (nlevels(cc) < 2) {
        cat("\n--- RDA conditioned on county: skipped, only one county present ---\n")
      } else {
        cat("\n--- partial RDA, conditioned on county ---\n")
        datc <- cbind(ei, county = cc)
        formc <- as.formula(paste("Xp_i ~", paste(names(ei), collapse = " + "), "+ Condition(county)"))
        rda_cty <- rda(formc, data = datc)
        print(RsquareAdj(rda_cty))
        a_cty <- anova.cca(rda_cty, permutations = N_PERM)
        print(a_cty)
        cat("\nby axis:\n"); print(anova.cca(rda_cty, by = "axis", permutations = N_PERM, cutoff = 0.05))
        cat("\nby term:\n"); print(anova.cca(rda_cty, by = "terms", permutations = N_PERM))
        saveRDS(list(r2 = RsquareAdj(rda_cty), anova = a_cty),
                file.path(GEA_DIR, paste0(tag, "_rda_county.rds")))
      }
    } else cat("\n--- RDA conditioned on county: no county file ---\n")
  }

  ### Outliers: loci loading beyond RDA_SD standard deviations on a leading axis
  naxes <- min(3, ncol(rda_part$CCA$v))
  load  <- scores(rda_part, choices = seq_len(naxes), display = "species", scaling = 3)
  outl  <- unique(unlist(lapply(seq_len(naxes), function(a) {
    z <- load[, a]; which(z < mean(z) - RDA_SD * sd(z) | z > mean(z) + RDA_SD * sd(z))
  })))
  cat("\nRDA outliers at", RDA_SD, "SD:", length(outl), "loci\n")

  rda_out <- data.frame(locus = colnames(Xp_i)[outl], stringsAsFactors = FALSE)
  if (length(outl) > 0) {
    cr <- cor(Xp_i[, outl, drop = FALSE], ei)
    w  <- max.col(abs(cr))
    rda_out$predictor <- colnames(ei)[w]
    rda_out$r <- round(cr[cbind(seq_along(outl), w)], 3)
    cat("\noutliers by predictor:\n"); print(table(rda_out$predictor))
  }

  tst <- NULL; padj <- NULL; hits <- integer(0); gif <- NA_real_
  if (RUN_LFMM) {
  cat("\n--- LFMM2, K =", N_PC, ", on", length(loci), "loci ---\n")
  mod <- lfmm2(input = Xi_i, env = as.matrix(ei), K = N_PC)

  ### ------------------------------------------------------------------
  ### THE TEST IS RUN IN BLOCKS OF LOCI, WHICH IS EXACT, NOT AN APPROXIMATION
  ### A genome-wide run of this script was killed for memory at 9,849,361
  ### loci. Measuring the two steps separately shows why: fitting the model
  ### costs about 2.5 MB per thousand loci, so about 24 GB here, while
  ### lfmm2.test costs about 10.5 MB per thousand, so about 103 GB. The test
  ### is the whole problem, and it does not need to see every locus at once.
  ### With full = TRUE, lfmm2.test regresses the genotypes on the latent
  ### factors, lm(Y ~ object@U), regresses the predictors on the same factors,
  ### which does not involve the genotypes at all, and then regresses one set
  ### of residuals on the other. Every one of those steps works down the
  ### columns of Y independently, and the latent factors are per individual,
  ### so a block of loci gives exactly the statistics it would have given
  ### inside a single call.
  ### The one quantity that is NOT per locus is the inflation factor, which
  ### lfmm2.test computes as median(F) over the median of the null F
  ### distribution across whatever loci it was handed. So the blocks are run
  ### with genomic.control = FALSE to get raw F scores, the factor is computed
  ### once from all of them together, and the p-values follow. That reproduces
  ### the single call exactly while holding one block at a time.
  ### ------------------------------------------------------------------
  nloci <- ncol(Xi_i)
  blocks <- split(seq_len(nloci), ceiling(seq_len(nloci) / LFMM_BLOCK))
  cat("testing in", length(blocks), "block(s) of up to", LFMM_BLOCK, "loci\n")
  fsc <- numeric(nloci); rsq <- numeric(nloci)
  for (b in blocks) {
    tb <- lfmm2.test(object = mod, input = Xi_i[, b, drop = FALSE],
                     env = as.matrix(ei), linear = TRUE, full = TRUE,
                     genomic.control = FALSE)
    fsc[b] <- as.numeric(tb$fscores)
    rsq[b] <- as.numeric(tb$adj.r.squared)
    rm(tb); gc(full = TRUE)
  }
  ### The calibration lfmm2.test would have applied, over every locus at once
  d_env <- ncol(ei); n_ind <- nrow(ei)
  gif_full <- median(fsc) / qf(0.5, d_env, n_ind - d_env - 1, lower.tail = FALSE)
  tst <- list(pvalues = pf(fsc / gif_full, d_env, n_ind - d_env - 1, lower.tail = FALSE),
              fscores = fsc, adj.r.squared = rsq, gif = gif_full)
  padj <- p.adjust(tst$pvalues, method = "BH")
  hits <- which(padj < LFMM_FDR)
  cat("LFMM loci at FDR", LFMM_FDR, ":", length(hits), "\n")

  ### used. Recomputing inflation from calibrated p-values, against a one
  ### degree of freedom distribution when the full test has as many degrees of
  ### freedom as predictors, measured nothing real.
  gif <- if (!is.null(tst$gif)) as.numeric(tst$gif) else NA_real_
  cat("genomic inflation factor reported by lfmm2.test:", round(gif, 3), "\n")
  if (!is.na(gif) && gif > 1.5) cat("  inflation is high; consider increasing K.\n")

  ### ------------------------------------------------------------------
  ### WHICH PREDICTOR DRIVES EACH LOCUS
  ### The test above uses full = TRUE, which asks whether a locus responds to
  ### the seven predictors TAKEN TOGETHER and returns one p-value. That is the
  ### right question for counting loci, and the wrong one for saying what they
  ### respond to. With full = FALSE the same model gives a z score per
  ### predictor. The fitted model is reused, so the latent factors are
  ### identical and the two tests are the same analysis asked differently.
  ### The calibration differs: with full = FALSE lfmm2.test computes one
  ### inflation factor PER PREDICTOR, as the median of that predictor's
  ### squared z scores over the null. So the blocks return raw z scores and
  ### the factors are computed once over every locus, exactly as a single
  ### call would.
  ### ------------------------------------------------------------------
  if (LFMM_BYVAR) {
    cat("\n--- LFMM2 per predictor, full = FALSE ---\n")
    d_env <- ncol(ei); nl <- ncol(Xi_i)
    zs <- matrix(0, nrow = d_env, ncol = nl)
    for (b in blocks) {
      tb <- lfmm2.test(object = mod, input = Xi_i[, b, drop = FALSE],
                       env = as.matrix(ei), linear = TRUE, full = FALSE,
                       genomic.control = FALSE)
      z <- tb$zscores
      if (is.null(dim(z))) z <- matrix(z, nrow = d_env)
      zs[, b] <- as.matrix(z)
      rm(tb, z); gc(full = TRUE)
    }
    gif_var <- apply(zs^2, 1, median) / qchisq(0.5, df = 1)
    names(gif_var) <- colnames(ei)
    pv <- pchisq(zs^2 / gif_var, df = 1, lower.tail = FALSE)
    padj_var <- t(apply(pv, 1, p.adjust, method = "BH"))
    hits_var <- rowSums(padj_var < LFMM_FDR)
    names(hits_var) <- colnames(ei)
    cat("inflation factor per predictor:\n"); print(round(gif_var, 3))
    cat("loci at FDR", LFMM_FDR, "per predictor:\n"); print(hits_var)
    ### the predictor with the smallest adjusted p, for loci significant anywhere
    best <- apply(padj_var, 2, which.min)
    any_hit <- apply(padj_var, 2, min) < LFMM_FDR
    cat("loci significant for at least one predictor:", sum(any_hit), "\n")
    cat("assigned to:\n"); print(table(colnames(ei)[best[any_hit]]))
    write.csv(data.frame(predictor = colnames(ei), gif = as.numeric(gif_var),
                         hits = as.integer(hits_var)),
              file.path(GEA_DIR, paste0(tag, "_lfmm_by_predictor.csv")), row.names = FALSE)
    writeLines(loci[any_hit], file.path(GEA_DIR, paste0(tag, "_lfmm_byvar_hits.txt")))
    ### The z-scores and the per-predictor p-values are saved, not just the
    ### summaries. Without them a per-predictor Manhattan or QQ plot cannot be
    ### drawn afterwards, because those need the whole distribution and the
    ### direction of effect, and an earlier version of this block discarded
    ### both. The matrices are predictors by loci, so they are large; that is
    ### the price of not having to refit to draw a figure.
    ### The Benjamini and Hochberg values are NOT saved. They are a
    ### deterministic function of pv alone, recomputed identically wherever
    ### they are needed, and storing a third matrix of the same size to hold
    ### something derivable is not worth the disk.
    saveRDS(list(gif = gif_var, hits = hits_var, loci = loci,
                 best_predictor = colnames(ei)[best], any_hit = any_hit,
                 predictors = colnames(ei), zscores = zs, pvalues = pv,
                 n = nrow(ei), K = N_PC, fdr = LFMM_FDR),
            file.path(GEA_DIR, paste0(tag, "_lfmm_byvar.rds")))
    rm(zs, pv, padj_var); gc(full = TRUE)
  }

  ### The same test with no latent factors at all, which is what a plain
  ### regression of genotype on environment would give. It is not a
  ### competitor: it shows how much the latent factors were removing.
  if (LFMM_UNCOND) {
    cat("\n--- no latent factors (K = 0 equivalent) ---\n")
    d_env <- ncol(ei); n_ind <- nrow(ei); nl <- ncol(Xi_i)
    fu <- numeric(nl)
    X0 <- as.matrix(ei)
    for (b in blocks) {
      Y <- Xi_i[, b, drop = FALSE]
      sm <- summary(lm(Y ~ X0))
      fu[b] <- sapply(sm, function(x) x$fstat[1])
      rm(Y, sm); gc(full = TRUE)
    }
    gif_u <- median(fu) / qf(0.5, d_env, n_ind - d_env - 1, lower.tail = FALSE)
    pu <- pf(fu / gif_u, d_env, n_ind - d_env - 1, lower.tail = FALSE)
    hu <- sum(p.adjust(pu, method = "BH") < LFMM_FDR)
    cat(sprintf("inflation factor with no latent factors: %.3f\n", gif_u))
    cat(sprintf("loci at FDR %s: %d  (with %d latent factors: %d)\n",
                LFMM_FDR, hu, N_PC, length(hits)))
    write.csv(data.frame(model = c("no_latent_factors", paste0("K_", N_PC)),
                         gif = c(gif_u, gif), hits = c(hu, length(hits))),
              file.path(GEA_DIR, paste0(tag, "_lfmm_unconditioned.csv")), row.names = FALSE)
    rm(fu, pu); gc(full = TRUE)
  }

  ### How many latent factors should there be? With a small subset the answer
  ### is not obvious, and the inflation factor is the usual guide: too few
  ### factors leaves structure behind and inflates it, too many absorb the
  ### signal. The sweep reports both so the choice is visible.
  if (nzchar(LFMM_K_SWEEP)) {
    cat("\n--- how the result depends on the number of latent factors ---\n")
    ks <- K_SWEEP_VALUES
    sw <- NULL
    d_env <- ncol(ei); n_ind <- nrow(ei)
    for (kk in ks) {
      mk <- lfmm2(input = Xi_i, env = as.matrix(ei), K = kk)
      fk <- numeric(ncol(Xi_i))
      for (b in blocks) {
        tb <- lfmm2.test(object = mk, input = Xi_i[, b, drop = FALSE], env = as.matrix(ei),
                         linear = TRUE, full = TRUE, genomic.control = FALSE)
        fk[b] <- as.numeric(tb$fscores); rm(tb); gc(full = TRUE)
      }
      gk <- median(fk) / qf(0.5, d_env, n_ind - d_env - 1, lower.tail = FALSE)
      pk <- pf(fk / gk, d_env, n_ind - d_env - 1, lower.tail = FALSE)
      hk <- sum(p.adjust(pk, method = "BH") < LFMM_FDR)
      cat(sprintf("  K = %d: inflation %.3f, loci at FDR %s: %d\n", kk, gk, LFMM_FDR, hk))
      sw <- rbind(sw, data.frame(K = kk, gif = gk, hits = hk))
      rm(mk, fk, pk); gc(full = TRUE)
    }
    write.csv(sw, file.path(GEA_DIR, paste0(tag, "_lfmm_k_sweep.csv")), row.names = FALSE)
  }

  }   ### end of the latent factor model

  both <- if (RUN_LFMM) intersect(colnames(Xp_i)[outl], loci[hits]) else character(0)
  if (RUN_LFMM) cat("\ndetected by both RDA and LFMM:", length(both), "loci\n")

  res <- list(
    tag = tag, n = length(idx), loci = loci,
    rda_r2 = RsquareAdj(rda_full), rda_anova = a_full,
    part_r2 = RsquareAdj(rda_part), part_anova = a_part,
    coef_full = coef(rda_full), coef_part = coef(rda_part), locus_scores = load,
    part_axis = a_axis, part_term = a_term,
    site_scores = scores(rda_part, display = "sites", scaling = 3),
    bp_scores   = scores(rda_part, display = "bp", scaling = 3),
    eig_prop    = tryCatch(summary(rda_part)$cont$importance[2, ], error = function(e) NA),
    ### Each model's own eigenvalue proportions. The offset scripts weight each
    ### constrained axis by its share of that model's constrained variance, so
    ### a model's offset must be weighted by its own eigenvalues and not by the
    ### other model's.
    eig_prop_full  = tryCatch(summary(rda_full)$cont$importance[2, ], error = function(e) NA),
    site_scores_full = tryCatch(scores(rda_full, display = "sites", scaling = 3), error = function(e) NA),
    bp_scores_full   = tryCatch(scores(rda_full, display = "bp", scaling = 3), error = function(e) NA),
    rda_outliers = rda_out, rda_loci = colnames(Xp_i),
    lfmm_run = RUN_LFMM,
    lfmm_p = tst$pvalues, lfmm_padj = padj, lfmm_hits = loci[hits],
    both = both, gif = gif,
    samples = rownames(Xi_i), env = ei, pcs = pci)

  saveRDS(res, file.path(GEA_DIR, paste0(tag, "_gea.rds")))
  ### Both fitted ordinations, kept beside the summary so that anything
  ### downstream can take eigenvalues, scores, or axis counts from the model
  ### itself without refitting. They are large, so they are separate files.
  saveRDS(rda_full, file.path(GEA_DIR, paste0(tag, "_rda_unconditioned.rds")))
  saveRDS(rda_part, file.path(GEA_DIR, paste0(tag, "_rda_conditioned.rds")))
  write.csv(rda_out, file.path(GEA_DIR, paste0(tag, "_rda_outliers.csv")), row.names = FALSE)
  writeLines(both, file.path(GEA_DIR, paste0(tag, "_shared_loci.txt")))
  invisible(res)
}

### Every individual in the keep list is Quino, so there is one analysis.
run_gea(seq_len(nrow(X)), "quino")
cat("\nWrote outputs to", GEA_DIR, "\n")
