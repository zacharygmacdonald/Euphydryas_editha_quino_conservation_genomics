### Author: Zachary G. MacDonald (zmacdona@ucr.edu)
### Claude (Anthropic) was used to standardize and format this script.

### Isolation by distance (IBD), resistance (IBR), and environment (IBE) for
### Quino, compared with maximum likelihood population effects (MLPE) models.
###
### Each model regresses pairwise genetic distance between individuals on one
### pairwise predictor. Pairs are not independent, since every individual
### appears in 58 of them, so MLPE gives each individual a random effect and
### lets every pair carry the random effects of both its members. This is the
### parameterisation of Clarke et al. (2002) as implemented in ResistanceGA's
### MLPE.lmm: build the model with lme4, then replace its random-effect design
### matrix with one in which each pair has a 1 for each of its two
### individuals. It is written out here rather than loaded from ResistanceGA,
### since no optimisation is being done and the package's dependencies are
### heavy; the fitting is the same.
###
### PREDICTORS
###   IBD  straight-line geographic distance between localities, km
###   IBR  Circuitscape resistance distance on each of the 13 surfaces,
###        including the flat surface, which is the resistance analogue of IBD
###   IBE  absolute difference between localities in each of the seven
###        environmental variables used in the GEA, alone and together with
###        distance (see THE MODEL SET below for why both)
### Each predictor is standardised, so its coefficient is the change in
### genetic distance per standard deviation and coefficients are comparable
### across models.
###
### Models are fitted by maximum likelihood, not REML, because REML
### likelihoods are not comparable between models with different fixed
### effects. Every model uses the same response, the same pairs, and the same
### random-effect structure, so AIC compares them directly.
###
### PAIRS WITHIN A SITE ARE KEPT. Individuals at the same site, including the
### Q12 and Q24 pairs, which fall in the same 300 m cell, have zero distance,
### zero resistance, and zero environmental difference between them. They are
### the pairs that fix the expected genetic distance at separation zero. Every
### model uses the same pairs, which is what AIC requires; see WITHIN_SITE
### below for dropping them instead.
###
### A LIMITATION. MLPE accounts for pairs sharing an individual, not for
### individuals sharing a locality. With one to four individuals per locality
### this is modest, but a locality-level analysis is the check if a result
### hinges on it.

required.pkg <- c("lme4", "Matrix", "openxlsx")
pkgs.not.installed <- required.pkg[!sapply(required.pkg, function(p) require(p, character.only=T))]
if (length(pkgs.not.installed) > 0) install.packages(pkgs.not.installed, dependencies=TRUE)
lapply(required.pkg, library, character.only = TRUE)

### The folder holding the analysis tree that the paths below are relative to.
### Set QUINO_DATA to that folder, or run with it as the working directory.
DATA <- Sys.getenv("QUINO_DATA", ".")
setwd(DATA)

IN_DIR   <- "Euphydryas/quino/data/mlpe_inputs"
CS_DIR   <- "Euphydryas/quino/circuitscape"   ### resistance surfaces and Circuitscape output, from the species distribution modelling
RES_DIR  <- "Euphydryas/quino/results"

G_CSV    <- file.path(IN_DIR, "quino_ibd_matrix.csv")
IND_CSV  <- file.path(IN_DIR, "individual_locality.csv")
ENV_CSV  <- file.path(IN_DIR, "locality_environment.csv")
ELEV_TSV <- Sys.getenv("QUINO_ELEV", "Euphydryas/quino/data/quino_elevations.tsv")   ### location_ID and elevation in m; the same values as
   ### inputs/locality_elevations.tsv in this repository
NODE_CSV <- file.path(CS_DIR, "surfaces", "site_nodes.csv")
CS_OUT   <- file.path(CS_DIR, "out")

### Elevation is included alongside the climate variables: it is the axis the
### colonisation hypothesis turns on, and it carries whatever the climate
### layers miss, such as the length of the flight season.
ENV_VARS <- c("elevation", "continentality", "temp_winter", "temp_summer",
              "precip_winter", "precip_summer", "EVI_median", "heatload")

for (f in c(G_CSV, IND_CSV, ENV_CSV, NODE_CSV, ELEV_TSV))
  if (!file.exists(f)) stop("missing input: ", f)
dir.create(RES_DIR, showWarnings = FALSE, recursive = TRUE)


################################################################################
### LOAD AND CHECK INPUTS
################################################################################

G <- as.matrix(read.csv(G_CSV, row.names = 1, check.names = FALSE))
stopifnot(nrow(G) == ncol(G),
          identical(rownames(G), colnames(G)),
          isTRUE(all.equal(G, t(G), check.attributes = FALSE)),
          all(diag(G) == 0))
N_IND <- nrow(G)
cat("genetic distance matrix:", N_IND, "individuals, range",
    round(min(G[lower.tri(G)]), 4), "to", round(max(G), 4), "\n")

### individual_locality.csv has a circuitscape_node column left as PENDING;
### nodes are taken from site_nodes.csv instead
ind <- read.csv(IND_CSV, stringsAsFactors = FALSE)
stopifnot(identical(ind$sample, rownames(G)))

env   <- read.csv(ENV_CSV,  stringsAsFactors = FALSE)
el    <- read.table(ELEV_TSV, sep = "\t", col.names = c("location_ID", "elevation"),
                    stringsAsFactors = FALSE)
env$elevation <- el$elevation[match(env$location_ID, el$location_ID)]
if (anyNA(env$elevation))
  stop("localities with no elevation: ",
       paste(env$location_ID[is.na(env$elevation)], collapse = ", "))
cat("elevation:", min(env$elevation), "to", max(env$elevation), "m\n")
nodes <- read.csv(NODE_CSV, stringsAsFactors = FALSE)
stopifnot(all(ENV_VARS %in% names(env)))

m_node <- match(ind$location_ID, nodes$location_ID)
if (any(is.na(m_node)))
  stop("localities with no Circuitscape node: ",
       paste(unique(ind$location_ID[is.na(m_node)]), collapse = ", "))
ind$node <- nodes$node[m_node]

### Geographic distance uses the node coordinates, which are in the same
### projected coordinate system as the surfaces, in metres
ind$x <- nodes$x[m_node]
ind$y <- nodes$y[m_node]

m_env <- match(ind$location_ID, env$location_ID)
if (any(is.na(m_env)))
  stop("localities with no environmental values: ",
       paste(unique(ind$location_ID[is.na(m_env)]), collapse = ", "))

N_NODE <- max(nodes$node)
cat("nodes:", N_NODE, "| localities:", length(unique(ind$location_ID)), "\n")
shared <- tapply(nodes$location_ID, nodes$node, function(v) paste(v, collapse = "+"))
shared <- shared[grepl("\\+", shared)]
if (length(shared)) cat("localities sharing a node:", paste(shared, collapse = "; "), "\n")


################################################################################
### CIRCUITSCAPE RESISTANCE DISTANCES
###
### Each *_resistances_3columns.out lists node, node, resistance for every pair
### of nodes. Circuitscape writes -1 for a pair it could not solve, so any
### negative value stops the script rather than entering a model.
################################################################################

cs_files <- list.files(CS_OUT, pattern = "_resistances_3columns\\.out$", full.names = TRUE)
if (!length(cs_files))
  stop("no Circuitscape outputs found in ", CS_OUT,
       ". If the folder is in iCloud, right-click it and choose Download Now.")

read_cs <- function(f) {
  d <- read.table(f, col.names = c("a", "b", "r"))
  d$a <- as.integer(round(d$a)); d$b <- as.integer(round(d$b))
  if (any(d$r < 0)) stop("unsolved pairs (negative resistance) in ", basename(f))
  R <- matrix(NA_real_, N_NODE, N_NODE)
  R[cbind(d$a, d$b)] <- d$r
  R[cbind(d$b, d$a)] <- d$r
  diag(R) <- 0
  if (anyNA(R)) stop("missing node pairs in ", basename(f))
  R
}
CS <- lapply(cs_files, read_cs)
names(CS) <- sub("_resistances_3columns\\.out$", "", basename(cs_files))
cat("resistance surfaces read:", length(CS), "\n  ", paste(names(CS), collapse = ", "), "\n")


################################################################################
### PAIRWISE TABLE
################################################################################

lt <- which(lower.tri(G), arr.ind = TRUE)
pairs <- data.frame(i = lt[, "col"], j = lt[, "row"])
pairs$node_i <- ind$node[pairs$i]
pairs$node_j <- ind$node[pairs$j]

### Pairs of individuals from the same site sit at zero on every predictor:
### zero distance, zero resistance, zero environmental difference. They are
### kept, because they carry the expected genetic distance between two
### individuals separated by nothing, which is where the fitted line starts.
### They can be dropped by setting WITHIN_SITE to FALSE; that lowers the
### marginal R-squared of every model by about 0.06 but leaves the
### environmental result unchanged, so nothing here depends on the choice.
WITHIN_SITE <- TRUE

n_all <- nrow(pairs)
if (!WITHIN_SITE) pairs <- pairs[pairs$node_i != pairs$node_j, ]
rownames(pairs) <- NULL
N_PAIR <- nrow(pairs)
N_WITHIN <- sum(pairs$node_i == pairs$node_j)
cat("pairs:", n_all, "in total,", N_PAIR, "analysed, of which",
    N_WITHIN, "are within a site\n")

pairs$sample_i <- ind$sample[pairs$i]
pairs$sample_j <- ind$sample[pairs$j]
pairs$gen      <- G[cbind(pairs$i, pairs$j)]
pairs$geo_km   <- sqrt((ind$x[pairs$i] - ind$x[pairs$j])^2 +
                         (ind$y[pairs$i] - ind$y[pairs$j])^2) / 1000

for (s in names(CS))
  pairs[[paste0("cs_", s)]] <- CS[[s]][cbind(pairs$node_i, pairs$node_j)]

for (v in ENV_VARS) {
  ev <- env[[v]][m_env]
  pairs[[paste0("env_", v)]] <- abs(ev[pairs$i] - ev[pairs$j])
}

write.csv(pairs, file.path(RES_DIR, "quino_MLPE_pairs.csv"), row.names = FALSE)


################################################################################
### MLPE
###
### mlpe() fits one model to any set of pairs. a and b identify the two members
### of each pair; they can be individuals or Circuitscape nodes, which is what
### lets the same function run the individual-level, node-level, and
### Riverside-only analyses below.
###
### The random-effect design matrix has one row per member and one column per
### pair, with a 1 for each of the pair's two members. lme4 is given a
### placeholder grouping factor with the same number of levels, purely so it
### builds random-effect structures of the right size; its design matrix is
### then replaced before fitting.
###
### Continuous predictors are standardised, so each coefficient is the change
### in genetic distance per standard deviation. A two-valued predictor, the
### different-county indicator, is left as 0 and 1, so its coefficient is the
### extra genetic distance between counties.
################################################################################

mlpe <- function(y, a, b, X = NULL) {
  ids <- sort(unique(c(a, b)))
  ia  <- match(a, ids); ib <- match(b, ids)
  n   <- length(y)
  Z   <- Matrix::sparseMatrix(i = c(ia, ib), j = rep(seq_len(n), 2), x = 1,
                              dims = c(length(ids), n))
  if (any(Matrix::rowSums(Z) == 0)) stop("a member appears in no pair")
  dat <- data.frame(y = y, grp = factor(rep_len(seq_along(ids), n),
                                        levels = seq_along(ids)))
  if (is.null(X)) {
    form <- y ~ 1 + (1 | grp)
  } else {
    for (nm in names(X)) {
      v <- X[[nm]]
      dat[[nm]] <- if (length(unique(v)) <= 2) as.numeric(v) else as.numeric(scale(v))
    }
    form <- as.formula(paste("y ~", paste(names(X), collapse = " + "), "+ (1 | grp)"))
  }
  mf <- lme4::lFormula(form, data = dat, REML = FALSE)
  if (nrow(mf$reTrms$Zt) != nrow(Z)) stop("random-effect dimensions do not match")
  mf$reTrms$Zt <- Z
  dfun <- do.call(lme4::mkLmerDevfun, mf)
  opt  <- lme4::optimizeLmer(dfun)
  lme4::mkMerMod(environment(dfun), opt, mf$reTrms, fr = mf$fr)
}

### Marginal R-squared, the share of variance explained by the fixed effects,
### in the Nakagawa and Schielzeth form that ResistanceGA reports through MuMIn
r2m <- function(m) {
  vf <- var(as.vector(lme4::getME(m, "X") %*% lme4::fixef(m)))
  vr <- as.numeric(lme4::VarCorr(m)$grp)
  ve <- sigma(m)^2
  vf / (vf + vr + ve)
}

fit_ind <- function(X) mlpe(pairs$gen, pairs$i, pairs$j, X)

coef_row <- function(m, term) {
  cf <- summary(m)$coefficients
  c(beta = cf[term, "Estimate"], t = cf[term, "t value"])
}

stopifnot("flat" %in% names(CS))
flat <- pairs$cs_flat
env_cols <- paste0("env_", ENV_VARS)

### County of each individual, from the node file, and whether a pair spans
### the two counties
ind$county <- nodes$county[m_node]
if (any(is.na(ind$county))) stop("individuals with no county")
pairs$diff_county <- as.numeric(ind$county[pairs$i] != ind$county[pairs$j])
cat("\ncounty pairs: ", sum(pairs$diff_county == 0), "within a county,",
    sum(pairs$diff_county == 1), "between counties\n")


################################################################################
### PART 1. SINGLE HYPOTHESES
###
### Each hypothesis alone: IBD, each resistance surface, each environmental
### variable. These rank the hypotheses, but a single environment model cannot
### say whether environment matters beyond distance, because environmental
### differences partly track distance.
################################################################################

specs <- c(
  list(null = NULL,
       IBD_geographic = data.frame(x = pairs$geo_km)),
  setNames(lapply(names(CS), function(s) data.frame(x = pairs[[paste0("cs_", s)]])),
           paste0("IBR_", names(CS))),
  setNames(lapply(ENV_VARS, function(v) data.frame(x = pairs[[paste0("env_", v)]])),
           paste0("IBE_", ENV_VARS))
)

cat("\nPART 1: fitting", length(specs), "single-hypothesis models\n")
fits <- lapply(specs, fit_ind)

tab <- do.call(rbind, lapply(names(fits), function(nm) {
  m <- fits[[nm]]
  data.frame(model  = nm,
             type   = if (nm == "null") "null" else sub("_.*", "", nm),
             k      = attr(logLik(m), "df"),
             logLik = as.numeric(logLik(m)),
             AIC    = AIC(m),
             beta   = if (nm == "null") NA else coef_row(m, "x")[["beta"]],
             t      = if (nm == "null") NA else coef_row(m, "x")[["t"]],
             R2m    = if (nm == "null") 0 else r2m(m),
             stringsAsFactors = FALSE)
}))
tab$dAIC   <- tab$AIC - min(tab$AIC)
tab$weight <- exp(-tab$dAIC / 2) / sum(exp(-tab$dAIC / 2))
tab <- tab[order(tab$AIC), ]
write.csv(tab, file.path(RES_DIR, "quino_MLPE_models.csv"), row.names = FALSE)

cat("\n=== single hypotheses ranked by AIC ===\n")
print(transform(tab, logLik = round(logLik, 1), AIC = round(AIC, 1),
                dAIC = round(dAIC, 2), weight = round(weight, 3),
                beta = signif(beta, 3), t = round(t, 2), R2m = round(R2m, 3)),
      row.names = FALSE)

single <- specs[names(specs) != "null"]
cm <- cor(sapply(single, function(d) d$x))
write.csv(round(cm, 3), file.path(RES_DIR, "quino_MLPE_predictor_correlations.csv"))


################################################################################
### PART 2. THE COUNTY TEST
###
### Riverside and San Diego differ in climate and are also genetically
### distinct, separated by a 75 km gap with no sampled sites. If the genetic
### break between counties is sharper than distance predicts, any variable that
### differs between counties will absorb it and look like an environmental
### effect. So each environmental variable is tested three ways:
###   a. distance + environment, against distance alone
###   b. distance + county + environment, against distance + county
###   c. Riverside pairs only, distance + environment against distance alone,
###      where the county split cannot contribute at all
### An environmental effect that holds in b and c is not the county split.
### Conditioning on county is conservative: where climate genuinely differs
### between counties, part of a real environmental effect is credited to
### county instead.
################################################################################

m_d   <- fit_ind(data.frame(distance = flat))
m_dc  <- fit_ind(data.frame(distance = flat, county = pairs$diff_county))
cat("\n=== does the county split add to distance? ===\n")
cat(sprintf("distance alone         AIC %.1f  R2m %.3f\n", AIC(m_d),  r2m(m_d)))
cat(sprintf("distance + county      AIC %.1f  R2m %.3f  (dAIC %.2f, county beta %.3g, t %.2f)\n",
            AIC(m_dc), r2m(m_dc), AIC(m_dc) - AIC(m_d),
            coef_row(m_dc, "county")[["beta"]], coef_row(m_dc, "county")[["t"]]))

### Riverside only: individuals and pairs within Riverside
riv <- ind$county[pairs$i] == "Riverside" & ind$county[pairs$j] == "Riverside"
pr  <- pairs[riv, ]
fit_riv <- function(X) mlpe(pr$gen, pr$i, pr$j, X)
m_riv_d <- fit_riv(data.frame(distance = pr$cs_flat))
cat(sprintf("\nRiverside only: %d pairs among %d individuals\n",
            nrow(pr), length(unique(c(pr$i, pr$j)))))

county_test <- do.call(rbind, lapply(ENV_VARS, function(v) {
  e  <- pairs[[paste0("env_", v)]]
  ma <- fit_ind(data.frame(distance = flat, environment = e))
  mb <- fit_ind(data.frame(distance = flat, county = pairs$diff_county, environment = e))
  mc <- fit_riv(data.frame(distance = pr$cs_flat, environment = pr[[paste0("env_", v)]]))
  data.frame(variable            = v,
             a_dAIC_vs_distance  = AIC(ma) - AIC(m_d),
             a_env_t             = coef_row(ma, "environment")[["t"]],
             b_dAIC_vs_dist_cty  = AIC(mb) - AIC(m_dc),
             b_env_t             = coef_row(mb, "environment")[["t"]],
             c_riv_dAIC          = AIC(mc) - AIC(m_riv_d),
             c_riv_env_t         = coef_row(mc, "environment")[["t"]],
             stringsAsFactors = FALSE)
}))
county_test <- county_test[order(county_test$b_dAIC_vs_dist_cty), ]
write.csv(county_test, file.path(RES_DIR, "quino_MLPE_county_test.csv"), row.names = FALSE)

cat("\n=== environment beyond distance, without and with the county split ===\n")
cat("(dAIC below zero favours adding the environmental variable)\n")
print(transform(county_test,
                a_dAIC_vs_distance = round(a_dAIC_vs_distance, 1), a_env_t = round(a_env_t, 2),
                b_dAIC_vs_dist_cty = round(b_dAIC_vs_dist_cty, 1), b_env_t = round(b_env_t, 2),
                c_riv_dAIC = round(c_riv_dAIC, 1), c_riv_env_t = round(c_riv_env_t, 2)),
      row.names = FALSE)


################################################################################
### PART 3. WHICH COMBINATION OF ENVIRONMENTAL VARIABLES?
###
### Every subset of the seven variables is fitted on top of distance and the
### county split, and ranked by AIC. Each variable's importance is the summed
### AIC weight of the models containing it, which does not depend on a single
### best model being clearly best.
###
### COLLINEARITY. Subsets containing any two variables whose pairwise
### differences correlate beyond COR_MAX are not fitted, since correlated
### predictors in one model split their effect unstably between them and can
### reverse sign, as continentality did against distance.
###
### A WARNING ABOUT COMPLEXITY. Because the effective sample is smaller than
### the number of pairs, AIC at the individual level rewards extra variables
### too generously and will favour large subsets. The same subsets are
### therefore also fitted at the level of Circuitscape nodes, 24 nodes and 276
### node pairs, where the sample is closer to the true number of independent
### units. A variable that matters should rank highly at both levels.
################################################################################

COR_MAX <- 0.7

env_cor <- cor(pairs[, env_cols])
dimnames(env_cor) <- list(ENV_VARS, ENV_VARS)
cat("\n=== correlations among environmental differences ===\n")
print(round(env_cor, 2))
write.csv(round(env_cor, 3), file.path(RES_DIR, "quino_MLPE_environment_correlations.csv"))

subsets <- unlist(lapply(0:length(ENV_VARS), function(k)
  combn(ENV_VARS, k, simplify = FALSE)), recursive = FALSE)
ok_subset <- sapply(subsets, function(s)
  length(s) < 2 || max(abs(env_cor[s, s][upper.tri(env_cor[s, s])])) <= COR_MAX)
cat(sprintf("\nsubsets: %d in total, %d excluded for |r| > %.1f, %d fitted\n",
            length(subsets), sum(!ok_subset), COR_MAX, sum(ok_subset)))
subsets <- subsets[ok_subset]

run_subsets <- function(y, a, b, dist, cty, envtab, level) {
  rows <- lapply(subsets, function(s) {
    X <- data.frame(distance = dist, county = cty)
    for (v in s) X[[v]] <- envtab[[v]]
    m <- mlpe(y, a, b, X)
    data.frame(level = level,
               variables = if (length(s)) paste(s, collapse = " + ") else "(none)",
               n_env = length(s), k = attr(logLik(m), "df"),
               AIC = AIC(m), R2m = r2m(m), stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  out$dAIC   <- out$AIC - min(out$AIC)
  out$weight <- exp(-out$dAIC / 2) / sum(exp(-out$dAIC / 2))
  out[order(out$AIC), ]
}

importance <- function(res) {
  sapply(ENV_VARS, function(v)
    sum(res$weight[sapply(strsplit(res$variables, " \\+ "), function(x) v %in% x)]))
}

### Individual level
env_ind <- setNames(lapply(env_cols, function(cc) pairs[[cc]]), ENV_VARS)
cat("\nfitting subsets at the individual level\n")
sub_ind <- run_subsets(pairs$gen, pairs$i, pairs$j, flat, pairs$diff_county,
                       env_ind, "individual")

### Node level: genetic distance averaged over all individual pairs between
### two nodes; predictors taken per node. Localities sharing a node must share
### environmental values, which is checked.
node_env <- do.call(rbind, lapply(sort(unique(ind$node)), function(nd) {
  locs <- unique(ind$location_ID[ind$node == nd])
  ev   <- env[match(locs, env$location_ID), ENV_VARS, drop = FALSE]
  if (nrow(unique(ev)) > 1)
    stop("localities sharing node ", nd, " differ in environment: ",
         paste(locs, collapse = ", "))
  data.frame(node = nd, county = unique(ind$county[ind$node == nd]), ev[1, , drop = FALSE])
}))

pairs$na <- pmin(pairs$node_i, pairs$node_j)
pairs$nb <- pmax(pairs$node_i, pairs$node_j)
### At the node level a pair of a node with itself would put the same node on
### both sides of the random effect, so only distinct node pairs are kept here
np <- aggregate(gen ~ na + nb, data = pairs[pairs$na != pairs$nb, ], FUN = mean)
np$flat <- CS[["flat"]][cbind(np$na, np$nb)]
np$diff_county <- as.numeric(node_env$county[match(np$na, node_env$node)] !=
                               node_env$county[match(np$nb, node_env$node)])
env_node <- setNames(lapply(ENV_VARS, function(v) {
  ev <- node_env[[v]]
  abs(ev[match(np$na, node_env$node)] - ev[match(np$nb, node_env$node)])
}), ENV_VARS)
cat(sprintf("node level: %d nodes, %d node pairs\n",
            length(unique(c(np$na, np$nb))), nrow(np)))

cat("fitting subsets at the node level\n")
sub_node <- run_subsets(np$gen, np$na, np$nb, np$flat, np$diff_county,
                        env_node, "node")

write.csv(rbind(sub_ind, sub_node), file.path(RES_DIR, "quino_MLPE_subsets.csv"),
          row.names = FALSE)

imp <- data.frame(variable = ENV_VARS,
                  importance_individual = importance(sub_ind),
                  importance_node       = importance(sub_node),
                  row.names = NULL)
imp <- imp[order(-imp$importance_node), ]
write.csv(imp, file.path(RES_DIR, "quino_MLPE_variable_importance.csv"), row.names = FALSE)

show_top <- function(res, n = 10) {
  top <- head(res, n)
  print(transform(top[, c("variables", "n_env", "AIC", "dAIC", "weight", "R2m")],
                  AIC = round(AIC, 1), dAIC = round(dAIC, 2),
                  weight = round(weight, 3), R2m = round(R2m, 3)),
        row.names = FALSE)
}

cat("\n=== top subsets, individual level (all include distance + county) ===\n")
show_top(sub_ind)
cat("\n=== top subsets, node level (all include distance + county) ===\n")
show_top(sub_node)
cat("\n=== variable importance, summed AIC weight (1 = in every supported model) ===\n")
print(transform(imp, importance_individual = round(importance_individual, 3),
                importance_node = round(importance_node, 3)), row.names = FALSE)

### Coefficients of the best node-level model, refitted at both levels
best_vars <- strsplit(sub_node$variables[1], " \\+ ")[[1]]
if (identical(best_vars, "(none)")) best_vars <- character(0)
Xi <- data.frame(distance = flat, county = pairs$diff_county)
Xn <- data.frame(distance = np$flat, county = np$diff_county)
for (v in best_vars) { Xi[[v]] <- env_ind[[v]]; Xn[[v]] <- env_node[[v]] }
cat("\n=== best node-level model:", sub_node$variables[1], "===\n")
cat("individual level:\n"); print(round(summary(mlpe(pairs$gen, pairs$i, pairs$j, Xi))$coefficients, 6))
cat("node level:\n");       print(round(summary(mlpe(np$gen, np$na, np$nb, Xn))$coefficients, 6))

write.csv(pairs, file.path(RES_DIR, "quino_MLPE_pairs.csv"), row.names = FALSE)

################################################################################
### THE COUNTY TEST AND MULTIVARIABLE ENVIRONMENT MODELS
###
### Riverside and San Diego differ in climate and are also genetically
### distinct, with no sampled sites in the 75 km between them. If the genetic
### break between the counties is sharper than distance predicts, any
### environmental variable that differs between counties will absorb it and
### look like isolation by environment. Two tests separate the two:
###
###   1. A county term, 1 for pairs spanning the two counties and 0 otherwise,
###      added alongside distance. Environment that still improves the model
###      with county in it explains more than the county break.
###   2. The same analysis on Riverside pairs only, where county is constant
###      and cannot drive anything.
###
### Within each, every combination of the seven environmental variables is
### fitted on top of distance (the flat surface), with and without the county
### term. Combinations in which any two environmental predictors, or an
### environmental predictor and distance, correlate above MAX_R are skipped,
### since their separate effects cannot be estimated (Dormann et al. 2013).
### County is exempt from that rule because separating it from distance is
### the point of the test; its correlation with distance is reported instead.
###
### Variable importance is the summed AIC weight of every model containing a
### variable. It is the more reliable answer to which variables matter, since
### several combinations often fit almost equally well and the single top
### model is then an arbitrary pick among them. AIC differences are inflated
### here for the reason given above, so all-subsets selection will lean toward
### models with more variables; read importance and the sign of effects, not
### the exact winner.
################################################################################

MAX_R <- 0.7

ind$county <- nodes$county[m_node]
if (!all(ind$county %in% c("Riverside", "San Diego")))
  stop("unexpected county values in site_nodes.csv: ",
       paste(unique(ind$county), collapse = ", "))
pairs$county_diff <- as.numeric(ind$county[pairs$i] != ind$county[pairs$j])

ENV_COLS <- paste0("env_", ENV_VARS)
subsets  <- c(list(character(0)),
              unlist(lapply(seq_along(ENV_COLS), function(k)
                combn(ENV_COLS, k, simplify = FALSE)), recursive = FALSE))

### Fits the full set of subset models on the pairs in rows. Individuals are
### re-indexed to those present, so the random-effect design matrix covers
### exactly the individuals in these pairs.
run_subsets <- function(rows, with_county, label) {
  P  <- pairs[rows, ]
  ii <- sort(unique(c(P$i, P$j)))
  Z  <- Matrix::sparseMatrix(i = match(c(P$i, P$j), ii),
                             j = rep(seq_len(nrow(P)), 2),
                             x = 1, dims = c(length(ii), nrow(P)))
  g  <- factor(rep_len(ind$sample[ii], nrow(P)), levels = ind$sample[ii])
  
  fit <- function(vars) {
    dat <- data.frame(y = P$gen, grp = g)
    for (v in vars) dat[[v]] <- as.numeric(scale(P[[v]]))
    form <- as.formula(paste("y ~", paste(vars, collapse = " + "), "+ (1 | grp)"))
    mf <- lme4::lFormula(form, data = dat, REML = FALSE)
    if (nrow(mf$reTrms$Zt) != nrow(Z)) stop("random-effect dimensions do not match")
    mf$reTrms$Zt <- Z
    dfun <- do.call(lme4::mkLmerDevfun, mf)
    opt  <- lme4::optimizeLmer(dfun)
    lme4::mkMerMod(environment(dfun), opt, mf$reTrms, fr = mf$fr)
  }
  
  ### collinearity filter, on the predictors as they enter this analysis
  cm <- cor(P[, c("cs_flat", ENV_COLS)])
  ok <- sapply(subsets, function(s) {
    v <- c("cs_flat", s)
    if (length(v) < 2) return(TRUE)
    r <- abs(cm[v, v]); diag(r) <- 0
    max(r) <= MAX_R
  })
  keep <- subsets[ok]
  
  county_opts <- if (with_county) c(FALSE, TRUE) else FALSE
  specs <- list()
  for (cty in county_opts) for (s in keep)
    specs[[length(specs) + 1]] <- c("cs_flat", if (cty) "county_diff", s)
  
  cat(sprintf("\n[%s] %d pairs, %d individuals; %d of %d environment combinations pass the r <= %.1f rule; fitting %d models\n",
              label, nrow(P), length(ii), length(keep), length(subsets), MAX_R, length(specs)))
  if (with_county)
    cat(sprintf("[%s] correlation of the county term with distance: %.3f\n",
                label, cor(P$cs_flat, P$county_diff)))
  
  fits <- lapply(specs, fit)
  res <- data.frame(
    county    = sapply(specs, function(v) "county_diff" %in% v),
    variables = sapply(specs, function(v) {
      e <- sub("^env_", "", setdiff(v, c("cs_flat", "county_diff")))
      if (length(e)) paste(e, collapse = " + ") else "(distance only)" }),
    n_env     = sapply(specs, function(v) length(setdiff(v, c("cs_flat", "county_diff")))),
    k         = sapply(fits, function(m) attr(logLik(m), "df")),
    logLik    = sapply(fits, function(m) as.numeric(logLik(m))),
    AIC       = sapply(fits, AIC),
    R2m       = sapply(fits, r2m),
    stringsAsFactors = FALSE)
  res$dAIC   <- res$AIC - min(res$AIC)
  res$weight <- exp(-res$dAIC / 2) / sum(exp(-res$dAIC / 2))
  o <- order(res$AIC)
  
  ### importance: summed weight of the models containing each variable
  terms <- c(if (with_county) "county_diff", ENV_COLS)
  imp <- data.frame(
    variable   = sub("^env_", "", terms),
    importance = sapply(terms, function(t) sum(res$weight[sapply(specs, function(v) t %in% v)])),
    n_models   = sapply(terms, function(t) sum(sapply(specs, function(v) t %in% v))),
    row.names = NULL, stringsAsFactors = FALSE)
  imp <- imp[order(-imp$importance), ]
  
  ### coefficients of the top model
  top <- fits[[o[1]]]
  cf  <- summary(top)$coefficients
  cf  <- data.frame(term = sub("^env_", "", rownames(cf)), estimate = cf[, "Estimate"],
                    se = cf[, "Std. Error"], t = cf[, "t value"], row.names = NULL)
  
  list(models = res[o, ], importance = imp, top_coefficients = cf,
       best_without_county = if (with_county) res[o, ][!res$county[o], ][1, ] else NULL,
       best_with_county    = if (with_county) res[o, ][ res$county[o], ][1, ] else NULL)
}

show_result <- function(r, label, file_stub) {
  write.csv(r$models,     file.path(RES_DIR, paste0(file_stub, "_models.csv")),     row.names = FALSE)
  write.csv(r$importance, file.path(RES_DIR, paste0(file_stub, "_importance.csv")), row.names = FALSE)
  write.csv(r$top_coefficients, file.path(RES_DIR, paste0(file_stub, "_top_coefficients.csv")),
            row.names = FALSE)
  
  cat(sprintf("\n=== %s: ten best models ===\n", label))
  print(transform(head(r$models, 10), logLik = round(logLik, 1), AIC = round(AIC, 1),
                  dAIC = round(dAIC, 2), weight = round(weight, 3), R2m = round(R2m, 3)),
        row.names = FALSE)
  cat(sprintf("\n=== %s: variable importance (summed AIC weight) ===\n", label))
  print(transform(r$importance, importance = round(importance, 3)), row.names = FALSE)
  cat(sprintf("\n=== %s: top model coefficients (standardised) ===\n", label))
  print(transform(r$top_coefficients, estimate = signif(estimate, 3),
                  se = signif(se, 3), t = round(t, 2)), row.names = FALSE)
}

### 1. all pairs, with and without the county term
all_res <- run_subsets(seq_len(nrow(pairs)), with_county = TRUE, label = "all pairs")
show_result(all_res, "all pairs", "quino_MLPE_subsets_all")

m_all  <- all_res$models
d_only <- m_all[m_all$variables == "(distance only)", ]
cat("\n=== THE COUNTY TEST, all pairs ===\n")
cat(sprintf("distance only:                  AIC %.1f\n", d_only$AIC[!d_only$county]))
cat(sprintf("distance + county:              AIC %.1f  (%+.1f)\n",
            d_only$AIC[d_only$county], d_only$AIC[d_only$county] - d_only$AIC[!d_only$county]))
cat(sprintf("best without county:            AIC %.1f  %s\n",
            all_res$best_without_county$AIC, all_res$best_without_county$variables))
cat(sprintf("best with county:               AIC %.1f  %s\n",
            all_res$best_with_county$AIC, all_res$best_with_county$variables))
cat(sprintf("environment beyond distance + county: %+.1f AIC\n",
            all_res$best_with_county$AIC - d_only$AIC[d_only$county]))
cat("(negative values favour the added terms)\n")

### 2. Riverside pairs only
riv_rows <- which(ind$county[pairs$i] == "Riverside" & ind$county[pairs$j] == "Riverside")
riv_res  <- run_subsets(riv_rows, with_county = FALSE, label = "Riverside only")
show_result(riv_res, "Riverside only", "quino_MLPE_subsets_riverside")

r_only <- riv_res$models[riv_res$models$variables == "(distance only)", ]
cat("\n=== THE COUNTY TEST, Riverside only ===\n")
cat(sprintf("distance only: AIC %.1f | best model: AIC %.1f  %s  (%+.1f)\n",
            r_only$AIC, riv_res$models$AIC[1], riv_res$models$variables[1],
            riv_res$models$AIC[1] - r_only$AIC))

################################################################################
### LOCALITY-LEVEL PERMUTATION TEST OF THE ENVIRONMENT EFFECT
###
### AIC treats the 1,654 pairs as if they carried 1,654 pieces of information.
### They do not: environment is measured at 24 nodes, so there are only 24
### independent environmental values, and a model with several environmental
### variables can fit their pairwise pattern well by chance. The test below
### asks how much improvement chance alone produces with this many variables
### and this few sites.
###
### Each permutation shuffles the environmental values among nodes, keeping
### each node's seven values together so their correlations are preserved, and
### recomputes every pairwise environmental difference. The genetic distances,
### the pairs, and distance itself are untouched. The whole selection is then
### rerun: every candidate combination is fitted and the best improvement over
### the baseline kept. Rerunning the selection matters, because the observed
### result is itself the best of many combinations; comparing it with a single
### fixed model would make chance look too weak.
###
### Two tests, matching the two county tests above:
###   all pairs       baseline distance + county; environment shuffled among
###                   nodes WITHIN each county, so the climatic contrast
###                   between the counties is kept in every permutation and
###                   the test is of environment beyond distance and county
###   Riverside only  baseline distance; environment shuffled among Riverside
###                   nodes
###
### The candidate combinations are those that passed the collinearity rule on
### the observed data, held fixed across permutations.
###
### p is the proportion of permutations whose best improvement is at least as
### large as the observed, counting the observed as one of them. 199
### permutations are used, which is the number the paper reports, and the run
### takes roughly ten to thirty minutes.
################################################################################

NPERM_ENV <- 199
set.seed(20260921)

### one row of environmental values per node; Q12 and Q24 share a node and
### have identical values, which is checked rather than assumed
node_ids <- sort(unique(ind$node))
node_env <- t(sapply(node_ids, function(nd) {
  locs <- unique(ind$location_ID[ind$node == nd])
  v <- as.matrix(env[match(locs, env$location_ID), ENV_VARS, drop = FALSE])
  if (nrow(v) > 1 && any(apply(v, 2, function(z) diff(range(z))) > 1e-9))
    stop("localities sharing node ", nd, " have different environmental values")
  v[1, ]
}))
rownames(node_env) <- node_ids
node_county <- sapply(node_ids, function(nd) unique(ind$county[ind$node == nd]))
names(node_county) <- node_ids

perm_test <- function(rows, base, strata_county, label) {
  P  <- pairs[rows, ]
  ii <- sort(unique(c(P$i, P$j)))
  Z  <- Matrix::sparseMatrix(i = match(c(P$i, P$j), ii),
                             j = rep(seq_len(nrow(P)), 2),
                             x = 1, dims = c(length(ii), nrow(P)))
  g  <- factor(rep_len(ind$sample[ii], nrow(P)), levels = ind$sample[ii])
  ni <- as.character(ind$node[P$i]); nj <- as.character(ind$node[P$j])
  
  aic_of <- function(X) {
    dat <- data.frame(y = P$gen, grp = g)
    for (v in names(X)) dat[[v]] <- as.numeric(scale(X[[v]]))
    form <- as.formula(paste("y ~", paste(names(X), collapse = " + "), "+ (1 | grp)"))
    mf <- lme4::lFormula(form, data = dat, REML = FALSE)
    mf$reTrms$Zt <- Z
    dfun <- do.call(lme4::mkLmerDevfun, mf)
    opt  <- lme4::optimizeLmer(dfun)
    AIC(lme4::mkMerMod(environment(dfun), opt, mf$reTrms, fr = mf$fr))
  }
  
  ### candidate combinations: non-empty, passing the collinearity rule on the
  ### observed data
  cm <- cor(P[, c("cs_flat", ENV_COLS)])
  cand <- Filter(function(s) {
    if (!length(s)) return(FALSE)
    v <- c("cs_flat", s); r <- abs(cm[v, v]); diag(r) <- 0
    max(r) <= MAX_R
  }, subsets)
  cand <- lapply(cand, function(s) sub("^env_", "", s))
  
  base_X   <- P[, base, drop = FALSE]
  base_aic <- aic_of(base_X)
  
  ### best improvement over the baseline, for a node-by-variable environment
  ### matrix
  best_gain <- function(E) {
    D <- lapply(ENV_VARS, function(v) abs(E[ni, v] - E[nj, v]))
    names(D) <- ENV_VARS
    min(sapply(cand, function(s) aic_of(cbind(base_X, as.data.frame(D[s])))) - base_aic)
  }
  
  obs <- best_gain(node_env)
  
  nodes_here <- unique(c(ni, nj))
  shuffle <- function() {
    E <- node_env
    for (cty in unique(node_county[nodes_here])) {
      grp_nodes <- nodes_here[node_county[nodes_here] == cty]
      E[grp_nodes, ] <- node_env[sample(grp_nodes), , drop = FALSE]
    }
    E
  }
  if (!strata_county) shuffle <- function() {
    E <- node_env
    E[nodes_here, ] <- node_env[sample(nodes_here), , drop = FALSE]
    E
  }
  
  cat(sprintf("\n[%s] permutation test: %d candidate combinations, %d permutations, baseline %s\n",
              label, length(cand), NPERM_ENV, paste(base, collapse = " + ")))
  t0 <- Sys.time()
  null <- numeric(NPERM_ENV)
  for (b in seq_len(NPERM_ENV)) {
    null[b] <- best_gain(shuffle())
    if (b == 5 || b %% 25 == 0) {
      el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
      cat(sprintf("  %d of %d done, about %.0f minutes left\n",
                  b, NPERM_ENV, el / b * (NPERM_ENV - b)))
    }
  }
  
  p <- (sum(null <= obs) + 1) / (NPERM_ENV + 1)
  list(label = label, observed = obs, null = null, p = p,
       null_median = median(null), null_q05 = as.numeric(quantile(null, 0.05)))
}

cat("\n=== LOCALITY-LEVEL PERMUTATION TESTS ===\n")
pt_all <- perm_test(seq_len(nrow(pairs)), base = c("cs_flat", "county_diff"),
                    strata_county = TRUE, label = "all pairs")
pt_riv <- perm_test(riv_rows, base = "cs_flat",
                    strata_county = FALSE, label = "Riverside only")

perm_summary <- do.call(rbind, lapply(list(pt_all, pt_riv), function(r)
  data.frame(analysis = r$label,
             observed_best_dAIC = r$observed,
             null_median_best_dAIC = r$null_median,
             null_5th_percentile = r$null_q05,
             p = r$p, n_perm = NPERM_ENV, stringsAsFactors = FALSE)))
write.csv(perm_summary, file.path(RES_DIR, "quino_MLPE_permutation_summary.csv"), row.names = FALSE)
write.csv(data.frame(analysis = rep(c(pt_all$label, pt_riv$label), each = NPERM_ENV),
                     best_dAIC = c(pt_all$null, pt_riv$null)),
          file.path(RES_DIR, "quino_MLPE_permutation_null.csv"), row.names = FALSE)

cat("\n=== permutation summary ===\n")
cat("best dAIC is the best improvement over the baseline; more negative is better\n")
print(transform(perm_summary, observed_best_dAIC = round(observed_best_dAIC, 1),
                null_median_best_dAIC = round(null_median_best_dAIC, 1),
                null_5th_percentile = round(null_5th_percentile, 1), p = round(p, 4)),
      row.names = FALSE)
cat("If the observed value is below the null 5th percentile, environment explains more\n",
    "than chance does with this many variables and sites.\n")

################################################################################
### SUMMER TEMPERATURE EXPRESSED AS KILOMETRES OF DISTANCE
###
### A fixed exchange rate between degrees and kilometres needs distance in
### plain kilometres, so this uses straight-line distance plus summer
### temperature. That model fits worse than the flat-surface version, because
### the effect of distance is closer to logarithmic, so the rate is an average
### across the 0.2 to 120 km range. The confidence interval is by the delta
### method and is too narrow for the same reason the AIC differences are
### inflated: pairs are treated as more independent than they are.
################################################################################

m_km  <- fit_ind(data.frame(km = pairs$geo_km, temp = pairs$env_temp_summer))
cf_km <- summary(m_km)$coefficients
v_km  <- as.matrix(vcov(m_km))[c("km", "temp"), c("km", "temp")]
bk <- cf_km["km", "Estimate"]; bt <- cf_km["temp", "Estimate"]
km_per_deg <- (bt / sd(pairs$env_temp_summer)) / (bk / sd(pairs$geo_km))
km_se <- abs(km_per_deg) * sqrt(v_km["temp", "temp"] / bt^2 + v_km["km", "km"] / bk^2 -
                                  2 * v_km["km", "temp"] / (bt * bk))
cat(sprintf("\n1 degree C of summer temperature difference = %.1f km (95%% CI %.1f to %.1f)\n",
            km_per_deg, km_per_deg - 1.96 * km_se, km_per_deg + 1.96 * km_se))


################################################################################
### VARIANCE PARTITIONING
###
### The same logic as varpart with dbRDA: fit every combination of the
### predictor sets and difference their marginal R-squared to split the
### explained variance into the part unique to each set and the parts they
### share. Three sets:
###   D  distance, the flat surface
###   E  environment, every environmental predictor in the best-supported
###      all-pairs model. Marginal R-squared has no adjustment for the number
###      of predictors, so a selected multivariable set may take somewhat more
###      variance than it earns.
###   C  county, 1 for pairs spanning the two counties
###
### Two caveats. Marginal R-squared divides by total variance including the
### random-effect variance, which shifts slightly between models, so the
### fractions are approximately rather than exactly additive, and a shared
### fraction can come out slightly negative; read a small negative value as
### zero. And these are unadjusted fractions, unlike those from varpart.
################################################################################

vp_env <- strsplit(all_res$models$variables[1], " \\+ ")[[1]]
if (identical(vp_env, "(distance only)")) stop("best model has no environmental predictors")
cat("\nvariance partitioning environment set:", paste(vp_env, collapse = ", "), "\n")
vp_sets <- list(D = data.frame(distance = pairs$cs_flat),
                E = setNames(pairs[, paste0("env_", vp_env), drop = FALSE], vp_env),
                C = data.frame(county = pairs$diff_county))
vp_r2 <- function(keys) r2m(fit_ind(do.call(cbind, unname(vp_sets[keys]))))
R <- list(D = vp_r2("D"), E = vp_r2("E"), C = vp_r2("C"),
          DE = vp_r2(c("D", "E")), DC = vp_r2(c("D", "C")), EC = vp_r2(c("E", "C")),
          DEC = vp_r2(c("D", "E", "C")))

### two sets, distance and environment
vp2 <- data.frame(
  fraction = c("distance alone", "environment alone", "shared by distance and environment",
               "total explained", "unexplained"),
  R2m = c(R$DE - R$E, R$DE - R$D, R$D + R$E - R$DE, R$DE, 1 - R$DE),
  stringsAsFactors = FALSE)

### three sets, adding county
vp3 <- data.frame(
  fraction = c("distance alone", "environment alone", "county split alone",
               "distance and environment", "distance and county split",
               "environment and county split",
               "all three", "total explained", "unexplained"),
  R2m = c(R$DEC - R$EC, R$DEC - R$DC, R$DEC - R$DE,
          R$DC + R$EC - R$C - R$DEC,
          R$DE + R$EC - R$E - R$DEC,
          R$DE + R$DC - R$D - R$DEC,
          R$D + R$E + R$C - R$DE - R$DC - R$EC + R$DEC,
          R$DEC, 1 - R$DEC),
  stringsAsFactors = FALSE)
stopifnot(abs(sum(vp3$R2m[1:7]) - R$DEC) < 1e-10)

vp_models <- data.frame(model = names(R), R2m = unlist(R), row.names = NULL)

cat("\n=== variance partitioning, marginal R2 ===\n")
cat("two sets: distance (flat surface) and environment (best-model predictors)\n")
print(transform(vp2, R2m = round(R2m, 3)), row.names = FALSE)
cat("\nthree sets: adding county\n")
print(transform(vp3, R2m = round(R2m, 3)), row.names = FALSE)

vp_sheet <- rbind(cbind(partition = "distance + environment", vp2),
                  cbind(partition = "distance + environment + county", vp3),
                  data.frame(partition = "model R2m", fraction = vp_models$model,
                             R2m = vp_models$R2m, stringsAsFactors = FALSE))
vp_sheet$R2m <- round(vp_sheet$R2m, 4)
write.csv(vp_sheet, file.path(RES_DIR, "quino_MLPE_variance_partition.csv"), row.names = FALSE)


################################################################################
### MODEL TABLES FOR THE MANUSCRIPT, WRITTEN TO ONE EXCEL WORKBOOK
###
### Every model table, here and in the CSVs above, is sorted by AIC, best
### supported first.
###
### The main table holds one model per hypothesis, every one fitted to the same
### 1,654 pairs by maximum likelihood, so their AIC values are directly
### comparable; delta AIC is relative to the best model in that table. Raw AIC
### is left out, since only differences carry meaning, and AIC weights are
### left out, since one model takes essentially all of the weight. The
### supplementary sheets hold the four supplementary tables behind it, named
### and ordered as in the paper (Tables S2 to S5), with column names matching
### the table captions. The permutation tests, the kilometre equivalent of
### summer temperature, and the variance partitioning are reported in the text
### and in the CSVs above, not as tables. Every sheet is written in 10-point
### type, with a border above and below the header row and below the last row.
################################################################################

### Readable names for the tables. The stored names are file and column
### names; these are what a reader should see. Every environmental predictor
### is the absolute difference between the two sites, which the table caption
### states rather than each row repeating it.
pretty_term <- function(x) {
  x <- sub("^env_", "", x)
  m <- c(flat = "distance (log)", distance = "distance (log)",
         cs_flat = "distance (log)", km = "distance",
         geographic = "distance", geo_km = "distance",
         county = "county split", county_diff = "county split",
         diff_county = "county split",
         elevation = "elevation", continentality = "continentality", temp_summer = "summer temp.",
         temp_winter = "winter temp.", precip_summer = "summer precip.",
         precip_winter = "winter precip.", EVI_median = "veg. greenness",
         heatload = "solar heat load", environment = "summer temp.")
  out <- unname(m[x])
  bad <- is.na(out)
  ### suitability surfaces: suit_lin_r4800 becomes "linear, 4.8 km"
  if (any(bad)) {
    sf <- sub("^suit_", "", x[bad])
    kind <- ifelse(grepl("^lin", sf), "linear", "exponential")
    rad  <- as.numeric(sub("^[a-z]+_r", "", sf))
    out[bad] <- ifelse(rad == 0, paste0("habitat resistance (", kind, ")"),
                       paste0("habitat resistance (", kind, ", ", rad, " m)"))
  }
  out
}
pretty_terms <- function(v) sapply(v, function(z) {
  if (is.na(z) || z %in% c("none", "(none)", "(distance only)")) return(z)
  paste(pretty_term(strsplit(z, " \\+ ")[[1]]), collapse = " + ")
}, USE.NAMES = FALSE)
pretty_model <- function(v) sapply(v, function(z) {
  if (z == "null") return("Null")
  if (z == "IBD_geographic") return("IBD (straight line)")
  if (z == "IBR_flat") return("IBD (log-like)")
  if (grepl("^IBR_", z)) return(paste0("IBR (", pretty_term(sub("^IBR_", "", z)), ")"))
  if (grepl("^IBE_", z)) return(paste0("IBE (", pretty_term(sub("^IBE_", "", z)), ")"))
  z
}, USE.NAMES = FALSE)

env_cols_of <- function(vars) {
  if (vars == "(distance only)") return(character(0))
  paste0("env_", strsplit(vars, " \\+ ")[[1]])
}
fit_named <- function(cols, county) {
  X <- data.frame(distance = pairs$cs_flat)
  if (county) X$county <- pairs$diff_county
  for (cl in cols) X[[sub("^env_", "", cl)]] <- pairs[[cl]]
  fit_ind(X)
}

### distance plus summer temperature, the clearest single climate variable
m_dt <- fit_ind(data.frame(distance = pairs$cs_flat, environment = pairs$env_temp_summer))

ibr_names <- names(fits)[grepl("^IBR_suit_", names(fits))]
best_of <- function(prefix) {
  nm <- ibr_names[startsWith(ibr_names, prefix)]
  nm[which.min(sapply(fits[nm], AIC))]
}
best_lin <- best_of("IBR_suit_lin")
best_exp <- best_of("IBR_suit_exp")

bwo <- all_res$best_without_county$variables
bwc <- all_res$best_with_county$variables

main_models <- list(
  list("Null", "none", fits[["null"]]),
  list("IBD (straight line)", "distance", fits[["IBD_geographic"]]),
  list("IBD (log-like)", "distance (log)", fits[["IBR_flat"]]),
  list("IBR (linear)", "habitat resistance (linear)", fits[[best_lin]]),
  list("IBR (exponential)", "habitat resistance (exponential)", fits[[best_exp]]),
  list("IBD (log-like) + county", "distance (log) + county split", fit_named(character(0), TRUE)),
  list("IBD (log-like) + IBE (summer temp.)", "distance (log) + summer temp.", m_dt),
  list("IBD (log-like) + IBE (best combination)",
       paste("distance (log) +", pretty_terms(bwo)), fit_named(env_cols_of(bwo), FALSE)),
  list("IBD (log-like) + county + IBE (best combination)",
       paste("distance (log) + county split +", pretty_terms(bwc)), fit_named(env_cols_of(bwc), TRUE))
)
main_tab <- do.call(rbind, lapply(main_models, function(x) {
  m <- x[[3]]
  data.frame(Hypothesis = x[[1]], Predictors = x[[2]],
             k = attr(logLik(m), "df"), logLik = as.numeric(logLik(m)),
             AIC = AIC(m), R2m = if (x[[1]] == "Null") 0 else r2m(m),
             stringsAsFactors = FALSE)
}))
main_tab$dAIC <- main_tab$AIC - min(main_tab$AIC)
### Column names as in the captions. Delta, superscript two and beta are
### written as escape codes so the script reads the same in any encoding.
caption_names <- function(d) {
  n <- names(d)
  n <- sub("^dAIC_", "\u0394AIC", n)
  n <- sub("^R2m_$", "R\u00b2m", n)
  n <- sub("^beta_$", "\u03b2", n)
  names(d) <- n
  d
}
main_tab <- main_tab[order(main_tab$AIC), ]   ### best supported first
main_tab <- data.frame(Model = main_tab$Hypothesis, Predictors = main_tab$Predictors,
                       k = main_tab$k, `log L` = round(main_tab$logLik, 1),
                       dAIC_ = round(main_tab$dAIC, 1), R2m_ = round(main_tab$R2m, 3),
                       check.names = FALSE, stringsAsFactors = FALSE)
main_tab <- caption_names(main_tab)

### drop-one: what the best all-pairs model loses without each variable
top_row  <- all_res$models[1, ]
top_vars <- env_cols_of(top_row$variables)
top_fit  <- fit_named(top_vars, top_row$county)
drop_one <- data.frame(variable = sub("^env_", "", top_vars),
                       dAIC_dropped = sapply(top_vars, function(v)
                         AIC(fit_named(setdiff(top_vars, v), top_row$county)) - AIC(top_fit)),
                       row.names = NULL, stringsAsFactors = FALSE)
### the county split is a separate switch rather than one of the environmental
### predictors, so it is dropped by refitting the best model without it
if (top_row$county)
  drop_one <- rbind(drop_one,
                    data.frame(variable = "county_diff",
                               dAIC_dropped = AIC(fit_named(top_vars, FALSE)) - AIC(top_fit),
                               stringsAsFactors = FALSE))

round_df <- function(d) {
  for (cl in names(d)) if (is.numeric(d[[cl]]))
    d[[cl]] <- if (all(d[[cl]] == round(d[[cl]]), na.rm = TRUE)) d[[cl]] else signif(d[[cl]], 4)
  d
}

### Table S2. Single-predictor models; columns as in the caption. log L is
### taken from tab, not t2: round_df cuts it to four significant figures,
### which turns every log L into a whole number; one decimal is wanted, as in Table S4
t2 <- round_df(tab)
table_s2 <- data.frame(Model = pretty_model(t2$model), k = t2$k,
                       `log L` = round(tab$logLik, 1), beta_ = t2$beta, t = round(t2$t, 2),
                       R2m_ = round(t2$R2m, 3), dAIC_ = round(t2$dAIC, 1),
                       check.names = FALSE, stringsAsFactors = FALSE)

### Table S3. Correlations among the single-predictor model predictors
cm_x <- round(cm, 3)
dimnames(cm_x) <- list(pretty_model(rownames(cm)), pretty_model(colnames(cm)))
table_s3 <- data.frame(Predictor = rownames(cm_x), cm_x, check.names = FALSE, row.names = NULL)

### Table S4. Ten best combinations for all pairs, then for Riverside County
### the county split was only tested across all pairs, so it is left blank
### for Riverside County
top10 <- function(res, label, county_tested) {
  d <- head(res$models, 10)
  data.frame(Analysis = label,
             `County split` = if (county_tested) ifelse(d$county, "yes", "no") else "",
             `Environmental predictors` = pretty_terms(d$variables),
             k = d$k, `log L` = round(d$logLik, 1), R2m_ = round(d$R2m, 3),
             dAIC_ = round(d$dAIC, 1), w = round(d$weight, 3),
             check.names = FALSE, stringsAsFactors = FALSE)
}
table_s4 <- rbind(top10(all_res, "All pairs", TRUE), top10(riv_res, "Riverside County", FALSE))

### Table S5. Predictor importance: summed AIC weights for both analyses, and
### the change in AIC when each predictor is dropped from the best all-pairs
### model (blank for predictors not in that model)
### a predictor excluded from every model by the collinearity rule has no
### weight to sum, so it is left blank rather than shown as zero
imp_of <- function(res, v) {
  i <- match(v, res$importance$variable)
  ifelse(is.na(i) | res$importance$n_models[i] == 0, NA, res$importance$importance[i])
}
imp_vars <- union(all_res$importance$variable, riv_res$importance$variable)
table_s5 <- data.frame(
  Predictor = pretty_terms(imp_vars),
  `Summed AIC weight, all pairs`       = round(imp_of(all_res, imp_vars), 3),
  `Summed AIC weight, Riverside County` = round(imp_of(riv_res, imp_vars), 3),
  `dAIC_ when dropped from best model, all pairs` =
    round(drop_one$dAIC_dropped[match(imp_vars, drop_one$variable)], 1),
  check.names = FALSE, stringsAsFactors = FALSE)
table_s5 <- table_s5[order(-table_s5[[2]]), ]

table_s2 <- caption_names(table_s2)
table_s4 <- caption_names(table_s4)
table_s5 <- caption_names(table_s5)

sheets <- list("Table 1"  = main_tab,
               "Table S2" = table_s2,
               "Table S3" = table_s3,
               "Table S4" = table_s4,
               "Table S5" = table_s5)

### 10-point type throughout; header row bordered above and below, last row
### bordered below
wb <- openxlsx::createWorkbook()
openxlsx::modifyBaseFont(wb, fontSize = 10)
st_head <- openxlsx::createStyle(fontSize = 10, border = "TopBottom")
st_last <- openxlsx::createStyle(fontSize = 10, border = "Bottom")
for (nm in names(sheets)) {
  d <- sheets[[nm]]
  openxlsx::addWorksheet(wb, nm)
  openxlsx::writeData(wb, nm, d, headerStyle = st_head, keepNA = FALSE)
  openxlsx::addStyle(wb, nm, st_last, rows = nrow(d) + 1, cols = seq_len(ncol(d)),
                     gridExpand = TRUE, stack = TRUE)
  openxlsx::setColWidths(wb, nm, cols = seq_len(ncol(d)), widths = "auto")
}
XLSX <- file.path(RES_DIR, "quino_MLPE_tables.xlsx")
openxlsx::saveWorkbook(wb, XLSX, overwrite = TRUE)

cat("\n=== main table ===\n")
print(main_tab, row.names = FALSE)

cat("\nWrote to", RES_DIR, ":\n  quino_MLPE_tables.xlsx (Table 1 and Tables S2 to S5)\n",
    " quino_MLPE_models.csv\n  quino_MLPE_coefficients.csv\n",
    " quino_MLPE_environment_beyond_distance.csv\n  quino_MLPE_pairs.csv\n",
    " quino_MLPE_predictor_correlations.csv\n",
    " quino_MLPE_subsets_all_{models,importance,top_coefficients}.csv\n",
    " quino_MLPE_subsets_riverside_{models,importance,top_coefficients}.csv\n",
    " quino_MLPE_permutation_summary.csv\n  quino_MLPE_permutation_null.csv\n")