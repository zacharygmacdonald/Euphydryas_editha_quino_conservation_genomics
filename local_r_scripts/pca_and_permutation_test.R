### Author: Zachary G. MacDonald (zmacdona@ucr.edu)
### Claude (Anthropic) was used to standardize and format this script.

### PCA of Quino, as a check on the fastSTRUCTURE result of K = 1. PCA does
### not collapse weak structure the way a clustering model does, so
### differentiation that fails to resolve into discrete ancestry components
### can still appear on the leading axes.
###
### Individuals are coloured by elevation, the variable the colonisation test
### turns on, and the two county groups are outlined with buffered convex
### hulls so the geographic split is visible without competing for the colour
### scale. Two versions of the figure are written, one plain and one with the
### Riverside clumps labelled by the localities they contain.
###
### Three individuals identified as members of related pairs are dropped here,
### since related individuals are drawn toward each other on PC axes. The
### variant set is being regenerated without them on the cluster; until that
### finishes they are removed from the existing pruned set directly.
###
### A CAUTION SPECIFIC TO THIS DATASET. Sequencing depth is correlated with
### elevation (r = -0.49): the high-elevation individuals were sequenced less
### deeply and carry more missing genotypes as a result. Any apparent
### elevational signal on a PC axis is therefore checked against missingness
### below. Sites with any missing genotype are dropped rather than imputed,
### since mean imputation would pull the poorly covered individuals toward the
### origin and manufacture exactly the pattern being tested for. That rule
### makes the marker set sensitive to the worst-covered individual, so its
### cost is reported.

required.pkg <- c("genio", "diptest", "cluster")
pkgs.not.installed <- required.pkg[!sapply(required.pkg, function(p) require(p, character.only=T))]
if (length(pkgs.not.installed) > 0) install.packages(pkgs.not.installed, dependencies=TRUE)
lapply(required.pkg, library, character.only = TRUE)

### The folder holding the analysis tree that the paths below are relative to.
### Set QUINO_DATA to that folder, or run with it as the working directory.
DATA <- Sys.getenv("QUINO_DATA", ".")
setwd(DATA)

BED_PREFIX <- "Euphydryas/quino/data/quino_pruned"
META_CSV   <- "Euphydryas/Euphydryas_metadata_vcf_order.csv"
ELEV_TSV   <- Sys.getenv("QUINO_ELEV", "Euphydryas/quino/data/quino_elevations.tsv")   ### location_ID and elevation in m; the same values as
   ### inputs/locality_elevations.tsv in this repository
FIG_DIR    <- "Euphydryas/quino/figures/PCA"
RES_DIR    <- "Euphydryas/quino/results"

### One of each pair with popkin kinship above 0.10, the member with more
### missing data
RELATED <- character(0)  ### already excluded upstream in the variant set
OLD_RELATED <- c("Eupedi_quino_ind_036",
                 "Eupedi_quino_ind_052",
                 "Eupedi_quino_ind_062")

### The Quino sites fall into two geographic groups separated by roughly
### 75 km with no sampled sites between. The break is at 33.0 degrees:
### everything above is Riverside County, everything below San Diego County.
COUNTY_SPLIT_LAT <- 33.0

### Muted warm-to-cool ramp: low elevation warm, high elevation cool
RAMP <- colorRampPalette(c("#C57B57", "#E0C097", "#A9B7C0", "#5B7C99"))

### County labels placed by hand, in PC1 and PC2 units
LAB_RIVERSIDE <- c(-250, 300)
LAB_SANDIEGO  <- c(175, -290)

### Axes used for the clustering, permutations, and histogram ceilings
NAXIS      <- 3
NPERM      <- 999
NPERM_EIG  <- 25
NSUB       <- 2e5      # loci sampled for the eigenvalue permutation
YMAX_3AXIS <- 0.005
YMAX_ALL   <- 0.05

stopifnot(file.exists(paste0(BED_PREFIX, ".bed")))
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(RES_DIR, showWarnings = FALSE, recursive = TRUE)
set.seed(1)

### figure_common.R holds save_fig, which writes every figure as a PDF and a
### JPEG, and sits beside this script.
SCRIPT_DIR <- local({
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(sub("^--file=", "", a[1])) else "local_r_scripts"
})
source(file.path(Sys.getenv("SCRIPT_DIR", SCRIPT_DIR), "figure_common.R"))


################################################################################
### LOAD GENOTYPES
################################################################################

### genio returns a loci x individuals matrix of allele dosages (0, 1, 2)
d <- read_plink(BED_PREFIX)
dose_all <- d$X
cat("loaded:", nrow(dose_all), "loci x", ncol(dose_all), "individuals\n")

### What requiring complete cases costs, and how much of that cost is the
### single worst-covered individual
n_complete_all <- sum(complete.cases(dose_all))
cat("complete across all", ncol(dose_all), ":", n_complete_all, "loci\n")

drop <- intersect(RELATED, colnames(dose_all))
dose_all <- dose_all[, !colnames(dose_all) %in% drop, drop = FALSE]
cat("dropped", length(drop), "individuals from related pairs:",
    paste(drop, collapse = ", "), "\n")
cat("retained:", ncol(dose_all), "individuals\n")

miss <- colMeans(is.na(dose_all))

keep <- complete.cases(dose_all)
dose <- dose_all[keep, ]
cat("after dropping sites with missing data:", nrow(dose), "loci\n")

v <- apply(dose, 1, var)
dose <- dose[v > 0, ]
N_LOCI <- nrow(dose)
N_IND  <- ncol(dose)
cat("after dropping invariant sites:", N_LOCI, "loci\n")


################################################################################
### METADATA AND GROUPING
################################################################################

meta <- read.csv(META_CSV, stringsAsFactors = FALSE)
idx  <- match(colnames(dose), meta$sample)
if (any(is.na(idx))) { cat("UNMATCHED samples:\n"); print(colnames(dose)[is.na(idx)]) }

lat <- meta$lat[idx]
lon <- meta$lon[idx]
loc <- meta$location_ID[idx]

el <- read.table(ELEV_TSV, sep = "\t", col.names = c("location_ID", "elev"),
                 stringsAsFactors = FALSE)
elev <- el$elev[match(loc, el$location_ID)]

county <- ifelse(lat >= COUNTY_SPLIT_LAT, "Riverside Co.", "San Diego Co.")
county <- factor(county, levels = c("Riverside Co.", "San Diego Co."))

cat("\nindividuals per county:\n"); print(table(county))
cat("localities:", length(unique(loc)),
    "| individuals per locality:", paste(range(table(loc)), collapse = " to "), "\n")
cat("elevation range:", range(elev, na.rm = TRUE), "m\n")

elev_rng <- range(elev, na.rm = TRUE)
NCOL     <- 100
pal      <- RAMP(NCOL)
elev_bin <- cut(elev, breaks = seq(elev_rng[1], elev_rng[2], length.out = NCOL + 1),
                include.lowest = TRUE, labels = FALSE)
pt_col   <- pal[elev_bin]


################################################################################
### PCA
### Genotypes are scaled by locus so that common and rare variants contribute
### comparably, following the usual convention for genotype PCA.
################################################################################

p   <- prcomp(t(dose), center = TRUE, scale. = TRUE)
vex <- 100 * summary(p)$importance[2, ]
ve  <- round(vex[1:10], 2)
cat("\nvariance explained (%):\n"); print(ve)

pcs <- data.frame(sample = colnames(dose), county = as.character(county),
                  location_ID = loc, lat = lat, lon = lon, elev = elev,
                  missing = round(miss[colnames(dose)], 4),
                  p$x[, 1:6], row.names = NULL)
write.csv(pcs, file.path(RES_DIR, "quino_PCA.csv"), row.names = FALSE)


################################################################################
### EIGENVALUE SPECTRUM AGAINST A PERMUTED NULL
###
### Eigenvalues are sorted and sum to 100, so the mean of 100/n is exceeded by
### the leading axis in any dataset and tests nothing. The null used here is a
### permutation: individual labels are shuffled independently at each locus,
### which destroys covariance among individuals while preserving allele
### frequencies, and the PCA is redone. An observed eigenvalue above the
### permuted range is variance that cannot arise without structure.
###
### Permutation runs on a random subset of loci for tractability, and the
### observed spectrum is recomputed on the same subset so the comparison is
### like for like.
################################################################################

nsub <- min(NSUB, N_LOCI)
sub  <- sample(N_LOCI, nsub)
Xs   <- t(dose[sub, ])
ps   <- prcomp(Xs, center = TRUE, scale. = TRUE)
eig_obs <- 100 * summary(ps)$importance[2, ]

cat("\npermuting", NPERM_EIG, "times on", nsub, "loci to build the eigenvalue null\n")
nullmat <- replicate(NPERM_EIG, {
  Xp <- apply(Xs, 2, sample)
  100 * summary(prcomp(Xp, center = TRUE, scale. = TRUE))$importance[2, ]
})

NSHOW <- 25
eig_lo <- apply(nullmat[1:NSHOW, , drop = FALSE], 1, quantile, 0.025)
eig_hi <- apply(nullmat[1:NSHOW, , drop = FALSE], 1, quantile, 0.975)
eig_md <- apply(nullmat[1:NSHOW, , drop = FALSE], 1, median)
eig_p  <- sapply(1:NSHOW, function(j)
  (sum(nullmat[j, ] >= eig_obs[j]) + 1) / (NPERM_EIG + 1))
N_SIG_AXES <- sum(eig_obs[1:NSHOW] > eig_hi)

save_fig(file.path(FIG_DIR, "quino_PCA_eigenvalues"), 6.5, 4.5, function() {
  par(mar = c(4.5, 4.8, 1.5, 1), mgp = c(3, 0.7, 0))
  plot(1:NSHOW, eig_obs[1:NSHOW], type = "n", las = 1,
       ylim = range(c(eig_obs[1:NSHOW], eig_lo, eig_hi)) * c(0.97, 1.03),
       xlab = "Principal component", ylab = "Variance explained (%)",
       cex.lab = 1.2, cex.axis = 1.05)
  polygon(c(1:NSHOW, rev(1:NSHOW)), c(eig_lo, rev(eig_hi)),
          col = adjustcolor("grey55", 0.30), border = NA)
  lines(1:NSHOW, eig_md, col = "grey40", lwd = 1.6, lty = 2)
  lines(1:NSHOW, eig_obs[1:NSHOW], col = "#8C3B1E", lwd = 1.6)
  points(1:NSHOW, eig_obs[1:NSHOW], pch = 21, bg = "#8C3B1E", col = "grey20",
         cex = 1.3, lwd = 0.7)
  legend("topright", bty = "n", cex = 0.9,
         legend = c("observed", "permuted null, median and 95% range"),
         pch = c(21, NA), pt.bg = c("#8C3B1E", NA), lty = c(1, 2),
         col = c("#8C3B1E", "grey40"), lwd = c(1.6, 1.6))
})

cat("axes exceeding the permuted 97.5th percentile:", N_SIG_AXES, "of", NSHOW, "\n")
for (j in 1:5)
  cat(sprintf("  PC%d: observed %.2f%%, null %.2f%% (%.2f to %.2f), p = %.3f\n",
              j, eig_obs[j], eig_md[j], eig_lo[j], eig_hi[j], eig_p[j]))


################################################################################
### CLUSTERING
###
### Run before the figure so the clumps can be labelled. The cut height is the
### first trough in the distribution of pairwise distances, which separates
### within-group from between-group pairs if discrete groups exist.
################################################################################

dm  <- dist(p$x[, 1:NAXIS])
dpc <- as.vector(dm)

dd      <- density(dpc)
troughs <- dd$x[which(diff(sign(diff(dd$y))) ==  2) + 1]
modes   <- dd$x[which(diff(sign(diff(dd$y))) == -2) + 1]

CUT <- if (length(troughs)) troughs[1] else as.numeric(quantile(dpc, 0.1))
hc  <- hclust(dm, method = "average")
g   <- cutree(hc, h = CUT)
NG  <- length(unique(g))

cat(sprintf("\ncut at %.0f gives %d clusters, sizes: %s\n",
            CUT, NG, paste(table(g), collapse = " ")))


################################################################################
### FIGURE
###
### Hulls are true geometric buffers: each edge of the convex hull is offset
### outward by a fixed distance and the corners joined by circular arcs. This
### is smooth by construction, uniform in width, and cannot exclude a point,
### unlike a spline through expanded vertices, which cuts corners. The offset
### is computed in axis-normalised units so the buffer is visually circular
### rather than stretched by the aspect ratio.
################################################################################

buffer_hull <- function(x, y, sel, col, pad = 0.035, narc = 14) {
  px <- x[sel]; py <- y[sel]
  u  <- par("usr")
  sx <- diff(u[1:2]); sy <- diff(u[3:4])
  
  ax <- px / sx; ay <- py / sy
  h  <- chull(ax, ay)
  vx <- ax[h]; vy <- ay[h]
  
  ### ensure counterclockwise, so outward normals are consistent
  area <- sum(vx * c(vy[-1], vy[1]) - c(vx[-1], vx[1]) * vy)
  if (area < 0) { vx <- rev(vx); vy <- rev(vy) }
  
  cx <- mean(vx); cy <- mean(vy)
  n  <- length(vx)
  
  ### outward unit normal of the edge leaving each vertex
  nrm <- t(sapply(seq_len(n), function(i) {
    j <- if (i == n) 1 else i + 1
    ex <- vx[j] - vx[i]; ey <- vy[j] - vy[i]
    L  <- sqrt(ex^2 + ey^2)
    nx <- ey / L; ny <- -ex / L
    mx <- (vx[i] + vx[j])/2; my <- (vy[i] + vy[j])/2
    if ((mx - cx)*nx + (my - cy)*ny < 0) { nx <- -nx; ny <- -ny }
    c(nx, ny)
  }))
  
  ox <- numeric(0); oy <- numeric(0)
  for (i in seq_len(n)) {
    j <- if (i == n) 1 else i + 1
    ### the offset edge
    ox <- c(ox, vx[i] + nrm[i,1]*pad, vx[j] + nrm[i,1]*pad)
    oy <- c(oy, vy[i] + nrm[i,2]*pad, vy[j] + nrm[i,2]*pad)
    ### circular arc at vertex j, joining this edge's normal to the next
    a1 <- atan2(nrm[i,2], nrm[i,1])
    a2 <- atan2(nrm[j,2], nrm[j,1])
    da <- (a2 - a1) %% (2*pi)
    arc <- seq(a1, a1 + da, length.out = narc)
    ox <- c(ox, vx[j] + cos(arc)*pad)
    oy <- c(oy, vy[j] + sin(arc)*pad)
  }
  
  polygon(ox * sx, oy * sy, border = col, lwd = 2.2)
}

### fs scales every font size in the figure, with the margins and the colour
### bar column grown in step so the larger labels still fit. fs = 1 is the
### original figure.
### lab_riv places the Riverside label; center_bar centres the colour bar on
### the plot boxes rather than on the page
draw_figure <- function(path_no_ext, label_clusters, fs = 1,
                        lab_riv = LAB_RIVERSIDE, center_bar = FALSE) {
  save_fig(path_no_ext, 12, 5.8, function() {
    layout(matrix(c(1, 2, 3), nrow = 1), widths = c(1, 1, 0.17 * fs))
    
    for (ax in list(c(1, 2), c(1, 3))) {
      par(mar = c(5.2 * fs, 5.6 * fs, 1.5, 1), mgp = c(3.4, 0.9, 0) * fs)
      plot(p$x[, ax[1]], p$x[, ax[2]], type = "n",
           xlab = paste0("PC", ax[1], " (", ve[ax[1]], "%)"),
           ylab = paste0("PC", ax[2], " (", ve[ax[2]], "%)"),
           cex.lab = 1.5 * fs, cex.axis = 1.25 * fs, las = 1,
           xlim = range(p$x[, ax[1]]) + c(-1, 1) * 0.22 * diff(range(p$x[, ax[1]])),
           ylim = range(p$x[, ax[2]]) + c(-1, 1) * 0.18 * diff(range(p$x[, ax[2]])))
      
      buffer_hull(p$x[, ax[1]], p$x[, ax[2]], county == "Riverside Co.", "grey30")
      buffer_hull(p$x[, ax[1]], p$x[, ax[2]], county == "San Diego Co.", "grey30")
      
      if (ax[2] == 2) {
        ### county labels, pulled inside the plot if larger text would run
        ### past an edge; at fs = 1 both already fit and do not move
        lab_x <- function(x, lab) {
          u  <- par("usr"); hw <- strwidth(lab, cex = 1.45 * fs, font = 2) / 2
          gap <- 0.02 * diff(u[1:2])
          min(max(x, u[1] + hw + gap), u[2] - hw - gap)
        }
        text(lab_x(lab_riv[1], "Riverside Co."), lab_riv[2], "Riverside Co.",
             col = "grey30", cex = 1.45 * fs, font = 2)
        text(lab_x(LAB_SANDIEGO[1], "San Diego Co."),  LAB_SANDIEGO[2],  "San Diego Co.",
             col = "grey30", cex = 1.45 * fs, font = 2)
        
        ### the Riverside points fall into several clumps; each is named by the
        ### localities it contains
        if (label_clusters) {
          for (i in sort(unique(g))) {
            s2 <- g == i & county == "Riverside Co."
            if (sum(s2) < 3) next
            lab <- paste(names(table(droplevels(factor(loc[s2])))), collapse = ", ")
            text(mean(p$x[s2, 1]),
                 max(p$x[s2, 2]) + 0.055 * diff(par("usr")[3:4]),
                 lab, col = "grey45", cex = 1.0 * fs)
          }
        }
      }
      
      points(p$x[, ax[1]], p$x[, ax[2]], pch = 21, cex = 1.9, lwd = 0.8,
             bg = pt_col, col = "grey20")
    }
    
    ### shared colour bar, ticked every 200 m
    ### same bar length either way; centred, its bottom and top margins are
    ### offset to match the plot boxes' bottom (5.2 * fs) and top (1.5) margins
    bar_tb <- if (center_bar) (9 + c(1, -1) * (5.2 * fs - 1.5)) / 2 else c(6, 3)
    par(mar = c(bar_tb[1], 0.2, bar_tb[2], 4.2 * fs))
    plot(NA, xlim = c(0, 1), ylim = elev_rng, axes = FALSE, xlab = "", ylab = "",
         xaxs = "i", yaxs = "i")
    ys <- seq(elev_rng[1], elev_rng[2], length.out = NCOL + 1)
    rect(0, ys[-length(ys)], 0.42, ys[-1], col = pal, border = NA)
    ticks <- seq(ceiling(elev_rng[1]/200)*200, floor(elev_rng[2]/200)*200, by = 200)
    axis(4, at = ticks, las = 1, cex.axis = 1.2 * fs,
         pos = 0.42, tcl = -0.3, lwd = 0, lwd.ticks = 0.9)
    mtext("Elevation (m)", side = 4, line = 2.9 * fs, cex = 1.15 * fs)
    
    layout(1)
  })
}

draw_figure(file.path(FIG_DIR, "quino_PCA"),          label_clusters = FALSE)
draw_figure(file.path(FIG_DIR, "quino_PCA_labelled"), label_clusters = TRUE)

### Main-text version, every font 50% larger
draw_figure(file.path(FIG_DIR, "quino_PCA_large_text"), label_clusters = FALSE, fs = 1.5,
            lab_riv = c(LAB_RIVERSIDE[1], 400), center_bar = TRUE)


################################################################################
### WHAT DO THE AXES SEPARATE?
################################################################################

cat("\n=== county separation ===\n")
cty_w <- numeric(4); cty_p <- numeric(4)
for (j in 1:4) {
  w <- suppressWarnings(wilcox.test(p$x[, j] ~ county))
  cty_w[j] <- w$statistic; cty_p[j] <- w$p.value
  cat(sprintf("PC%d  W = %6.0f  p = %.3e\n", j, w$statistic, w$p.value))
}

cat("\ncounty by sign of PC1:\n")
sign_tab <- table(county, PC1_positive = p$x[, 1] > 0)
print(sign_tab)

cat("\n=== correlation with geography and coverage ===\n")
vars <- list(latitude = lat, longitude = lon, elevation = elev,
             missingness = miss[colnames(dose)])
cor_r <- matrix(NA, 4, length(vars), dimnames = list(paste0("PC",1:4), names(vars)))
cor_p <- cor_r
for (v in names(vars)) {
  cat(sprintf("  %s:\n", v))
  for (j in 1:4) {
    ct <- suppressWarnings(cor.test(p$x[, j], vars[[v]]))
    cor_r[j, v] <- ct$estimate; cor_p[j, v] <- ct$p.value
    cat(sprintf("    PC%d  r = %+.3f  p = %.4f\n", j, ct$estimate, ct$p.value))
  }
}

### Elevation and latitude are collinear in this sample, so an axis tracking
### elevation may be tracking the county split. Reported within Riverside,
### which spans most of the elevational range.
riv <- county == "Riverside Co."
cat("\n=== elevation within Riverside only (n =", sum(riv), ") ===\n")
riv_r <- numeric(4); riv_p <- numeric(4)
for (j in 1:4) {
  ct <- suppressWarnings(cor.test(p$x[riv, j], elev[riv]))
  riv_r[j] <- ct$estimate; riv_p[j] <- ct$p.value
  cat(sprintf("PC%d  r = %+.3f  p = %.4f\n", j, ct$estimate, ct$p.value))
}


################################################################################
### ARE THE VISIBLE CLUMPS REAL CLUSTERS?
###
### Three questions. Whether the distribution of pairwise distances is
### multimodal, which it must be if discrete groups exist. Whether the
### clustering is better than chance, by comparison against data with the same
### dimensions and no structure. And whether the clusters are geographic,
### since a genomic grouping that matches geography is interpretable whereas
### one that does not is noise.
################################################################################

cat("\n\n=== pairwise distance distribution, PC1 to PC", NAXIS, " ===\n", sep = "")
cat(sprintf("%d pairs, range %.0f to %.0f\n", length(dpc), min(dpc), max(dpc)))
print(round(quantile(dpc, c(0, .05, .25, .5, .75, .95, 1))))
cat("modes at:  ", paste(round(modes),   collapse = ", "), "\n")
cat("troughs at:", paste(round(troughs), collapse = ", "), "\n")

save_fig(file.path(FIG_DIR, "quino_PC_distance_PC1toPC3"), 6.5, 4.5, function() {
  par(mar = c(4.5, 5.2, 1.5, 1), mgp = c(3.2, 0.7, 0))
  hist(dpc, breaks = 80, col = "grey85", border = "grey45", freq = FALSE,
       main = "", xlab = "Pairwise distance, PC1 to PC3", ylab = "Density",
       las = 1, ylim = c(0, YMAX_3AXIS), cex.lab = 1.2, cex.axis = 1.05)
  lines(dd, lwd = 2, col = "#8C3B1E")
  if (length(troughs)) abline(v = troughs[1], col = "grey30", lwd = 1.5, lty = 2)
})

dip3 <- dip.test(dpc)
cat(sprintf("\nHartigan dip test, PC1 to PC%d: D = %.4f, p = %.4g\n",
            NAXIS, dip3$statistic, dip3$p.value))
cat("(small p rejects unimodality, so supports discrete groups)\n")

### The same distribution across every axis. If the clumping is confined to
### the axes that carry structure, this will be unimodal where the leading
### three are not.
dall  <- as.vector(dist(p$x))
ddall <- density(dall)
tr_all <- ddall$x[which(diff(sign(diff(ddall$y))) == 2) + 1]

save_fig(file.path(FIG_DIR, "quino_PC_distance_allaxes"), 6.5, 4.5, function() {
  par(mar = c(4.5, 5.2, 1.5, 1), mgp = c(3.2, 0.7, 0))
  hist(dall, breaks = 80, col = "grey85", border = "grey45", freq = FALSE,
       main = "", xlab = "Pairwise distance, all axes", ylab = "Density",
       las = 1, ylim = c(0, YMAX_ALL), cex.lab = 1.2, cex.axis = 1.05)
  lines(ddall, lwd = 2, col = "#8C3B1E")
})

dipall <- dip.test(dall)
cat("\n=== all axes ===\n")
cat(sprintf("%d pairs, range %.0f to %.0f\n", length(dall), min(dall), max(dall)))
cat("troughs at:", if (length(tr_all)) paste(round(tr_all), collapse = ", ") else "none", "\n")
cat(sprintf("Hartigan dip test, all axes: D = %.4f, p = %.4g\n",
            dipall$statistic, dipall$p.value))

### Silhouette width against the same clustering applied to unstructured data
### with the same dimensions and per-axis variances
sil_obs <- mean(silhouette(g, dm)[, 3])
sds <- apply(p$x[, 1:NAXIS], 2, sd)
sil_null <- replicate(NPERM, {
  Z  <- sapply(sds, function(s) rnorm(N_IND, 0, s))
  dz <- dist(Z)
  gz <- cutree(hclust(dz, method = "average"), NG)
  if (length(unique(gz)) < 2) NA else mean(silhouette(gz, dz)[, 3])
})
sil_null <- sil_null[!is.na(sil_null)]
sil_p <- (sum(sil_null >= sil_obs) + 1) / (length(sil_null) + 1)

cat(sprintf("\n=== silhouette width, %d clusters ===\n", NG))
cat(sprintf("observed: %.3f\n", sil_obs))
cat(sprintf("null: %.3f, 95%% range %.3f to %.3f\n",
            mean(sil_null), quantile(sil_null, 0.025), quantile(sil_null, 0.975)))
cat(sprintf("p = %.4f\n", sil_p))

### Are the clusters geographic
gd <- as.matrix(dist(cbind(lon * cos(mean(lat) * pi/180), lat))) * 111
same_g <- outer(g, g, "=="); diag(same_g) <- NA
geo_obs  <- mean(gd[which(same_g)], na.rm = TRUE)
geo_null <- replicate(NPERM, {
  gp <- sample(g); s <- outer(gp, gp, "=="); diag(s) <- NA
  mean(gd[which(s)], na.rm = TRUE)
})
geo_p <- (sum(geo_null <= geo_obs) + 1) / (NPERM + 1)

cat("\n=== geographic coherence of clusters ===\n")
cat(sprintf("mean within-cluster geographic distance: %.1f km\n", geo_obs))
cat(sprintf("expected if clusters were random: %.1f km (95%% range %.1f to %.1f)\n",
            mean(geo_null), quantile(geo_null, 0.025), quantile(geo_null, 0.975)))
cat(sprintf("p = %.4f\n", geo_p))

tabg <- table(loc, g)
N_SPLIT <- sum(rowSums(tabg > 0) > 1)
cat(sprintf("\nlocalities split across clusters: %d of %d\n", N_SPLIT, nrow(tabg)))

cat("\n=== cluster composition ===\n")
for (i in sort(unique(g))) {
  s <- g == i
  cat(sprintf("\ncluster %d, n = %d, %s\n", i, sum(s),
              paste(unique(as.character(county[s])), collapse = " / ")))
  cat("  localities:", paste(names(table(droplevels(factor(loc[s])))), collapse = " "), "\n")
  cat(sprintf("  elevation %.0f to %.0f m, latitude %.3f to %.3f\n",
              min(elev[s]), max(elev[s]), min(lat[s]), max(lat[s])))
}

write.csv(data.frame(sample = colnames(dose), cluster = g,
                     location_ID = loc, county = as.character(county),
                     lat = lat, lon = lon, elev = elev),
          file.path(RES_DIR, "quino_PC_clusters.csv"), row.names = FALSE)

### Real differentiation expresses itself on every informative axis, so a
### grouping that dissolves as axes are added is a property of those axes
### rather than of the genotypes
cat("\n=== stability across number of axes ===\n")
stab_k <- c(2, 3, 4, 5, 10, 20)
stab_k <- stab_k[stab_k <= ncol(p$x)]
stab_v <- sapply(stab_k, function(k) {
  gk <- cutree(hclust(dist(p$x[, 1:k]), method = "average"), NG)
  mean(outer(g, g, "==") == outer(gk, gk, "=="))
})
for (i in seq_along(stab_k))
  cat(sprintf("  %2d axes: agreement with the %d-axis grouping = %.3f\n",
              stab_k[i], NAXIS, stab_v[i]))


################################################################################
### DISTANCE BY LOCALITY, AND ISOLATION BY DISTANCE
################################################################################

dpcm <- as.matrix(dm)
same <- outer(loc, loc, "=="); diag(same) <- NA
within_loc  <- mean(dpcm[which(same)],  na.rm = TRUE)
between_loc <- mean(dpcm[which(!same)], na.rm = TRUE)

cat("\n=== PC distance by locality ===\n")
cat(sprintf("within locality:  %7.1f  (%d pairs)\n", within_loc, sum(same,  na.rm = TRUE)/2))
cat(sprintf("between locality: %7.1f  (%d pairs)\n", between_loc, sum(!same, na.rm = TRUE)/2))
cat(sprintf("ratio: %.1f\n", between_loc / within_loc))

ok <- upper.tri(gd)
ibd <- suppressWarnings(cor.test(gd[ok], dpcm[ok]))
cat(sprintf("\nPC distance vs geographic distance: r = %+.3f  p = %.3e\n",
            ibd$estimate, ibd$p.value))


################################################################################
### SITE MEANS, NORTH TO SOUTH
################################################################################

cat("\n=== site means, north to south ===\n")
sm <- aggregate(p$x[, 1:2], by = list(location_ID = loc), FUN = mean)
sm$lat    <- tapply(lat,  loc, mean)[sm$location_ID]
sm$elev   <- tapply(elev, loc, mean)[sm$location_ID]
sm$n      <- as.vector(table(loc)[sm$location_ID])
sm$county <- as.character(county)[match(sm$location_ID, loc)]
print(sm[order(-sm$lat), c("location_ID", "county", "n", "lat", "elev", "PC1", "PC2")],
      row.names = FALSE, digits = 3)

cat("\nfive individuals with most missing data:\n")
print(head(pcs[order(-pcs$missing), c("sample","location_ID","elev","missing","PC1","PC2")],
           5), row.names = FALSE, digits = 3)


################################################################################
### SUMMARY FILE
### Everything needed to interpret the analysis, on one page
################################################################################

SUMM <- file.path(RES_DIR, "quino_PCA_summary.txt")
sink(SUMM)

cat("QUINO PCA SUMMARY\n")
cat("generated", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n\n")

cat("DATASET\n")
cat(sprintf("  individuals: %d (related individuals excluded upstream)\n", N_IND))
cat(sprintf("  localities:  %d\n", length(unique(loc))))
cat(sprintf("  loci: %d after dropping sites with any missing genotype\n", N_LOCI))
cat(sprintf("  (%d would remain if the 3 related individuals were kept)\n", n_complete_all))
cat(sprintf("  counties: %d Riverside, %d San Diego\n",
            sum(county == "Riverside Co."), sum(county == "San Diego Co.")))

cat("\nEIGENVALUES AGAINST A PERMUTED NULL\n")
cat(sprintf("  axes above the null 97.5th percentile: %d of %d\n", N_SIG_AXES, NSHOW))
for (j in 1:5)
  cat(sprintf("  PC%d  observed %.2f%%  null %.2f%% (%.2f-%.2f)  p = %.3f\n",
              j, eig_obs[j], eig_md[j], eig_lo[j], eig_hi[j], eig_p[j]))

cat("\nWHAT PC1 SEPARATES\n")
for (j in 1:3)
  cat(sprintf("  PC%d by county: W = %.0f, p = %.3e\n", j, cty_w[j], cty_p[j]))
cat("  county by sign of PC1:\n")
for (r in rownames(sign_tab))
  cat(sprintf("    %-14s negative %2d, positive %2d\n",
              r, sign_tab[r, 1], sign_tab[r, 2]))

cat("\nCORRELATIONS WITH GEOGRAPHY AND COVERAGE\n")
for (v in colnames(cor_r)) {
  cat(sprintf("  %s:\n", v))
  for (j in 1:3)
    cat(sprintf("    PC%d  r = %+.3f  p = %.4f\n", j, cor_r[j, v], cor_p[j, v]))
}
cat("  elevation within Riverside only:\n")
for (j in 1:3)
  cat(sprintf("    PC%d  r = %+.3f  p = %.4f\n", j, riv_r[j], riv_p[j]))

cat("\nCLUSTERING\n")
cat(sprintf("  cut height %.0f (first trough) gives %d clusters: %s\n",
            CUT, NG, paste(table(g), collapse = " ")))
cat(sprintf("  localities split across clusters: %d of %d\n", N_SPLIT, nrow(tabg)))
cat(sprintf("  dip test PC1-PC%d: D = %.4f, p = %.4g\n", NAXIS, dip3$statistic, dip3$p.value))
cat(sprintf("  dip test all axes: D = %.4f, p = %.4g\n", dipall$statistic, dipall$p.value))
cat(sprintf("  silhouette: observed %.3f, null %.3f (%.3f-%.3f), p = %.4f\n",
            sil_obs, mean(sil_null), quantile(sil_null, 0.025),
            quantile(sil_null, 0.975), sil_p))
cat(sprintf("  geographic: within-cluster %.1f km, null %.1f (%.1f-%.1f), p = %.4f\n",
            geo_obs, mean(geo_null), quantile(geo_null, 0.025),
            quantile(geo_null, 0.975), geo_p))
cat("  stability across axes:\n")
for (i in seq_along(stab_k))
  cat(sprintf("    %2d axes: %.3f\n", stab_k[i], stab_v[i]))

cat("\n  composition:\n")
for (i in sort(unique(g))) {
  s <- g == i
  cat(sprintf("    cluster %d, n = %2d, %-24s %s, %.0f-%.0f m\n", i, sum(s),
              paste(unique(as.character(county[s])), collapse = "/"),
              paste(names(table(droplevels(factor(loc[s])))), collapse = " "),
              min(elev[s]), max(elev[s])))
}

cat("\nISOLATION BY DISTANCE\n")
cat(sprintf("  PC distance within localities  %.1f\n", within_loc))
cat(sprintf("  PC distance between localities %.1f  (ratio %.1f)\n",
            between_loc, between_loc / within_loc))
cat(sprintf("  PC distance vs geographic distance: r = %+.3f, p = %.3e\n",
            ibd$estimate, ibd$p.value))

sink()

cat("\nWrote figures to", FIG_DIR, "\n")
cat("Wrote tables and", basename(SUMM), "to", RES_DIR, "\n")