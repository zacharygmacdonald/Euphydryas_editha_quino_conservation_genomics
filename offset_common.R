###  offset_common.R. Shared pieces of the genomic offset calculation, sourced
### by every script that computes an offset so that all of them weight, place,
### and measure in exactly the same way.
###
### Author: Zachary G. MacDonald (zmacdona@ucr.edu)
### Claude (Anthropic) was used to standardize and format this script.
###
### THE OFFSET. An individual, locality, or site is placed in the constrained
### ordination by multiplying its standardised predictor vector by the model's
### canonical coefficients. Substituting a second set of predictors, future
### climate or another place, gives a second position. The offset is the
### distance between the two positions, with each constrained axis weighted by
### its share of the model's constrained variance, after Capblancq and
### Forester. An axis that captures most of the genotype-environment
### relationship therefore counts for more than a trailing axis that captures
### little.
###
### ONE MODEL, ONE SET OF WEIGHTS. Two ordinations are fitted: an
### unconditioned model, and a model conditioned on genetic principal
### components. Their eigenvalues differ, so each model's offset must be
### weighted by its own eigenvalue proportions. Weighting one model's
### displacements with the other model's axis variance mixes two fits and is
### what offset_axis_weights() exists to prevent: it takes the model name and
### returns that model's weights, and it stops if they were not saved.
###
### THE AXIS COUNT IS A CHOICE, NOT A DERIVATION. The number of axes comes
### from the conditioned model's by-axis permutation test, and the same count
### is then applied to the unconditioned model. Testing the unconditioned
### model's axes separately would need its own permutations, and the two models
### would then be summed over different numbers of axes, which would make their
### offsets harder to compare rather than easier. The count is applied to both
### deliberately, and a different choice is defensible.

### Settings
OFFSET_AXIS_P <- 0.05       # significance cut for the by-axis permutation test
OFFSET_MODELS <- c(conditioned = "conditioned", unconditioned = "unconditioned")

### How many constrained axes the offset is summed over. Taken from the
### conditioned fit's by-axis test, and applied to both models.
offset_axis_count <- function(gea) {
  n <- sum(gea$part_axis[["Pr(>F)"]] < OFFSET_AXIS_P, na.rm = TRUE)
  if (n < 1) {
    warning("no constrained axis is significant; the offset rests on a ",
            "relationship not distinguishable from chance. Using one axis.")
    n <- 1
  }
  min(n, ncol(gea$coef_part))
}

### A model's own axis weights, renormalised over the axes used.
offset_axis_weights <- function(gea, model = c("conditioned", "unconditioned"),
                                naxes = offset_axis_count(gea)) {
  model <- match.arg(model)
  ev <- if (model == "conditioned") gea$eig_prop else gea$eig_prop_full
  nm <- if (model == "conditioned") "eig_prop" else "eig_prop_full"
  if (is.null(ev) || all(is.na(ev)))
    stop("the ", model, " model's eigenvalue proportions (", nm, ") are not in ",
         "the fit. Using the other model's weights would silently mix two ",
         "models, so refit with gea_rda_lfmm.R rather than substituting them.")
  ev <- as.numeric(ev)
  if (length(ev) < naxes)
    stop("the ", model, " model has ", length(ev), " axis proportions but ",
         naxes, " axes were asked for")
  w <- ev[seq_len(naxes)]
  if (!all(is.finite(w)) || sum(w) <= 0)
    stop("the ", model, " model's axis proportions are not usable: ",
         paste(w, collapse = ", "))
  w / sum(w)
}

### The canonical coefficients of one model, by name.
offset_coefficients <- function(gea, model = c("conditioned", "unconditioned")) {
  model <- match.arg(model)
  if (model == "conditioned") gea$coef_part else gea$coef_full
}

### Positions in the constrained ordination. Z holds standardised predictors,
### one row per individual, locality, or site.
rda_position <- function(B, Z, naxes) {
  keep <- intersect(rownames(B), colnames(Z))
  if (!length(keep)) stop("no predictor name is shared by the coefficients and the data")
  P <- as.matrix(Z[, keep, drop = FALSE]) %*% B[keep, seq_len(naxes), drop = FALSE]
  rownames(P) <- rownames(Z)
  P
}

### The offset between two positions, or between two matched sets of positions.
weighted_offset <- function(p1, p2, w) {
  d2 <- (as.matrix(p2) - as.matrix(p1))^2
  if (is.null(dim(p1)) || nrow(as.matrix(p1)) == 1) sqrt(sum(w * as.numeric(d2)))
  else sqrt(as.numeric(d2 %*% w))
}

### Standardise predictors on a stored centre and scale. The ordination was
### fitted on predictors standardised within the sample, so anything compared
### with it must use the SAME centre and scale. Restandardising future layers
### would erase exactly the shift the offset measures.
standardise_on <- function(x, centre, scale) {
  Z <- scale(as.matrix(x), center = centre, scale = scale)
  attr(Z, "scaled:center") <- NULL; attr(Z, "scaled:scale") <- NULL
  as.data.frame(Z)
}
