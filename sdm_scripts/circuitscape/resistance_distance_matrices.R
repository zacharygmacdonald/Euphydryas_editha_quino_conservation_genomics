### Author: Kentaro Matsunaga (kenmat@g.ucla.edu)
### Claude (Anthropic) was used to standardize and format this script.

### Reads every Circuitscape result and builds:
###   matrices/site_pairs.csv               one row per pair of localities,
###                                         one column per surface
###   matrices/individual_pairs.csv         one row per pair of individuals
###   matrices/individuals.csv              placeholder individual IDs, in
###                                         locality order
###   matrices/resistance_matrices.rds      locality and individual matrices
###                                         as R objects
###   matrices/surface_summary.csv          checks for each surface
###
### Individual IDs are placeholders (<location_ID>_<k>). Individuals at one
### locality share every resistance value, so lining them up with the genomic
### data needs only the mapping from sample ID to location_ID, which
### local_r_scripts/mlpe_landscape_models.R does.
###
### Shared settings and functions are in circuitscape/cs_common.R. Set
### QUINO_SDM to the folder above circuitscape/; it defaults to the current
### directory.

source(file.path(Sys.getenv("QUINO_SDM", "."),
                 "circuitscape", "cs_common.R"))

surfaces <- read.csv(file.path(surf_dir, "surfaces.csv"), stringsAsFactors = FALSE)
sites    <- read.csv(file.path(surf_dir, "site_nodes.csv"), stringsAsFactors = FALSE)
n_nodes  <- max(sites$node)
site_ids <- sites$location_ID

### ---- read Circuitscape output ---------------------------------------------

site_mats <- list()
summ <- list()
for (nm in surfaces$surface) {
  f <- file.path(out_dir, paste0(nm, "_resistances.out"))
  if (!file.exists(f)) {
    warning("missing Circuitscape output for ", nm)
    next
  }
  nm_mat <- read_cs_out(f)
  got <- as.integer(rownames(nm_mat))
  if (!setequal(got, seq_len(n_nodes))) {
    stop(nm, ": expected nodes 1-", n_nodes, ", got ", paste(got, collapse = ","))
  }
  n_disc <- sum(nm_mat[upper.tri(nm_mat)] < 0)
  if (n_disc > 0) {
    warning(nm, ": ", n_disc, " node pairs are disconnected (-1); set to NA")
    nm_mat[nm_mat < 0] <- NA
  }
  m <- nm_mat[as.character(sites$node), as.character(sites$node)]
  dimnames(m) <- list(site_ids, site_ids)
  m[outer(sites$node, sites$node, "==")] <- 0   # same site or same cell
  site_mats[[nm]] <- m
  summ[[nm]] <- data.frame(surface = nm, disconnected_pairs = n_disc)
}
if (!length(site_mats)) stop("no Circuitscape output found in ", out_dir)
done <- names(site_mats)
cat(sprintf("%d of %d surfaces have output\n", length(done), nrow(surfaces)))

### ---- distances and pair tables ---------------------------------------------

euclid <- as.matrix(dist(cbind(sites$x, sites$y))) / 1000
dimnames(euclid) <- list(site_ids, site_ids)

pair_type <- function(c1, c2) {
  ifelse(c1 == c2, paste0("within_", gsub(" ", "_", c1)), "between")
}

sp <- which(upper.tri(euclid), arr.ind = TRUE)
sp <- sp[order(sp[, 1], sp[, 2]), , drop = FALSE]
site_pairs <- data.frame(
  site1 = site_ids[sp[, 1]], site2 = site_ids[sp[, 2]],
  cluster1 = sites$cluster[sp[, 1]], cluster2 = sites$cluster[sp[, 2]],
  same_node = sites$node[sp[, 1]] == sites$node[sp[, 2]],
  euclid_km = euclid[sp]
)
site_pairs$pair_type <- pair_type(site_pairs$cluster1, site_pairs$cluster2)
for (nm in done) site_pairs[[nm]] <- site_mats[[nm]][sp]

### individuals, in site order
ind <- data.frame(
  ind_id      = unlist(mapply(function(s, n) paste0(s, "_", seq_len(n)),
                              sites$location_ID, sites$n_sequenced, SIMPLIFY = FALSE)),
  location_ID = rep(sites$location_ID, sites$n_sequenced),
  cluster     = rep(sites$cluster, sites$n_sequenced),
  node        = rep(sites$node, sites$n_sequenced)
)
si <- match(ind$location_ID, site_ids)

ip <- which(upper.tri(diag(nrow(ind))), arr.ind = TRUE)
ip <- ip[order(ip[, 1], ip[, 2]), , drop = FALSE]
ind_pairs <- data.frame(
  ind1 = ind$ind_id[ip[, 1]], ind2 = ind$ind_id[ip[, 2]],
  site1 = ind$location_ID[ip[, 1]], site2 = ind$location_ID[ip[, 2]],
  cluster1 = ind$cluster[ip[, 1]], cluster2 = ind$cluster[ip[, 2]],
  same_site = ind$location_ID[ip[, 1]] == ind$location_ID[ip[, 2]],
  same_node = ind$node[ip[, 1]] == ind$node[ip[, 2]],
  euclid_km = euclid[cbind(si[ip[, 1]], si[ip[, 2]])]
)
ind_pairs$pair_type <- pair_type(ind_pairs$cluster1, ind_pairs$cluster2)
for (nm in done) ind_pairs[[nm]] <- site_mats[[nm]][cbind(si[ip[, 1]], si[ip[, 2]])]

ind_mats <- lapply(site_mats, function(m) {
  x <- m[si, si]
  dimnames(x) <- list(ind$ind_id, ind$ind_id)
  x
})

cat(sprintf("%d sites, %d site pairs; %d individuals, %d individual pairs\n",
            nrow(sites), nrow(site_pairs), nrow(ind), nrow(ind_pairs)))
print(table(ind_pairs$pair_type))

### ---- sanity summary ------------------------------------------------------
### Spearman correlation with straight-line distance. A surface that only
### reproduces distance will sit near the flat surface here.

cor_within <- function(nm, type) {
  k <- if (type == "all") !site_pairs$same_node else
       site_pairs$pair_type == type & !site_pairs$same_node
  suppressWarnings(cor(site_pairs[[nm]][k], site_pairs$euclid_km[k],
                       method = "spearman", use = "complete.obs"))
}
types <- c("all", sort(unique(site_pairs$pair_type[site_pairs$pair_type != "between"])))
summ <- do.call(rbind, summ)
for (tp in types) {
  summ[[paste0("rho_euclid_", tp)]] <- round(sapply(done, cor_within, type = tp), 3)
}
summ$min_res <- signif(sapply(done, function(nm) min(site_pairs[[nm]][!site_pairs$same_node], na.rm = TRUE)), 4)
summ$max_res <- signif(sapply(done, function(nm) max(site_pairs[[nm]], na.rm = TRUE)), 4)
summ <- merge(surfaces[, c("surface", "variable", "transform", "radius_m")], summ, by = "surface")
summ <- summ[order(summ$variable, summ$transform, summ$radius_m), ]
print(summ, row.names = FALSE)

### ---- write -----------------------------------------------------------------

write.csv(site_pairs, file.path(mat_dir, "site_pairs.csv"), row.names = FALSE)
write.csv(ind_pairs,  file.path(mat_dir, "individual_pairs.csv"), row.names = FALSE)
write.csv(ind,        file.path(mat_dir, "individuals.csv"), row.names = FALSE)
write.csv(summ,       file.path(mat_dir, "surface_summary.csv"), row.names = FALSE)
saveRDS(list(sites = sites, individuals = ind, surfaces = surfaces[surfaces$surface %in% done, ],
             euclid_site_km = euclid, site = site_mats, individual = ind_mats),
        file.path(mat_dir, "resistance_matrices.rds"))
cat("Wrote site_pairs.csv, individual_pairs.csv, individuals.csv,",
    "surface_summary.csv, resistance_matrices.rds to", mat_dir, "\n")
