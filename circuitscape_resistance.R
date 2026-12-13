# Author: Kentaro Matsunaga (kenmat@g.ucla.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# circuitscape_resistance.R. Builds resistance surfaces for Quino from
# present-day habitat suitability and writes one Circuitscape INI file per
# surface (stage surfaces), then collects the Circuitscape pairwise resistances
# into locality and individual resistance matrices and pair tables (stage
# matrices). Circuitscape.jl runs between the two stages, through
# circuitscape_pairwise_resistance.jl.
#
# Inputs:  $OUT_DIR/sdm/predictions/full_host_random_present.tif (present-day
#          Quino suitability from species_distribution_models.R);
#          $DATA_DIR/sdm/circuitscape/data/quino_localities_for_SDM.csv
#          (localities: location_ID, county, lat, lon, and n_sequenced);
#          matrices stage only:
#          $OUT_DIR/sdm/circuitscape/buffer_<km>km/out/<surface>_resistances.out
#          (from circuitscape_pairwise_resistance.jl)
# Outputs: $OUT_DIR/sdm/circuitscape/buffer_<km>km/surfaces/ (<surface>.asc,
#          nodes.asc, site_nodes.csv, surfaces.csv, surfaces_stack.tif, and
#          filled_cells.tif);
#          $OUT_DIR/sdm/circuitscape/buffer_<km>km/ini/<surface>.ini;
#          $OUT_DIR/sdm/circuitscape/buffer_<km>km/matrices/ (site_pairs.csv,
#          individual_pairs.csv, individuals.csv, surface_summary.csv, and
#          resistance_matrices.rds)
# Usage:   CS_BUFFER_KM=20 Rscript circuitscape_resistance.R surfaces|matrices

### It runs in two stages, with Circuitscape.jl between them:
###
###   surfaces  fills interior NA holes in suitability, builds every
###             resistance surface and the grid of focal nodes, and writes
###             one Circuitscape INI file per surface
###   matrices  reads every Circuitscape result and builds locality and
###             individual resistance matrices and pair tables
###
### Run order:
###   Rscript circuitscape_resistance.R surfaces
###   julia circuitscape_pairwise_resistance.jl
###   Rscript circuitscape_resistance.R matrices
###
### CS_BUFFER_KM (default 20) sets the buffer around the sampling localities
### and must be the same for all three steps; each buffer has its own folder,
### $OUT_DIR/sdm/circuitscape/buffer_<km>km/. Resistance surfaces are derived
### from habitat suitability only.

### Shared settings and functions

suppressPackageStartupMessages(library(terra))

### Paths

### Inputs are read from $DATA_DIR/sdm/ and $OUT_DIR/sdm/, and every output
### goes under $OUT_DIR/sdm/circuitscape/, the same layout
### species_distribution_models.R uses.
script_dir <- function() {
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else getwd()
}
REPO     <- script_dir()
DATA_DIR <- Sys.getenv("DATA_DIR", file.path(REPO, "data"))
OUT_DIR  <- Sys.getenv("OUT_DIR",  file.path(REPO, "results"))
cs_dir   <- file.path(OUT_DIR, "sdm", "circuitscape")

sites_csv <- file.path(DATA_DIR, "sdm", "circuitscape", "data", "quino_localities_for_SDM.csv")

### Present-day Quino suitability from species_distribution_models.R: full
### predictor set, with the host-plant layer and random background points.
### File: $OUT_DIR/sdm/predictions/<set>_<host>_<bias>_present.tif
suit_run   <- "full_host_random"
suit_file  <- file.path(OUT_DIR, "sdm", "predictions",
                        paste0(suit_run, "_present.tif"))
suit_layer <- 1          # continuous suitability layer

### Buffer around the site bounding box, in km. Each buffer gets its own
### folder ($OUT_DIR/sdm/circuitscape/buffer_<km>km/), so runs with different
### buffers do not overwrite each other.
### Set it per run from the shell, the same for both stages:
###   CS_BUFFER_KM=50 Rscript circuitscape_resistance.R surfaces
buffer_km <- as.numeric(Sys.getenv("CS_BUFFER_KM", "20"))
if (is.na(buffer_km) || buffer_km <= 0) stop("CS_BUFFER_KM must be a positive number")
buffer_m  <- buffer_km * 1000
run_dir   <- file.path(cs_dir, sprintf("buffer_%gkm", buffer_km))

surf_dir  <- file.path(run_dir, "surfaces")  # .asc resistance grids + nodes
ini_dir   <- file.path(run_dir, "ini")
out_dir   <- file.path(run_dir, "out")       # Circuitscape output
mat_dir   <- file.path(run_dir, "matrices")
for (d in c(surf_dir, ini_dir, out_dir, mat_dir)) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}
cat(sprintf("Buffer: %g km -> %s\n", buffer_km, run_dir))

### Circuitscape.jl builds result names by splitting output_file on ".out",
### so no folder in these paths may contain the string ".out". The INI files
### hold absolute paths, so the check is on the absolute folder.
stopifnot(!grepl(".out", normalizePath(out_dir), fixed = TRUE))

### Settings

### circular window radii (m); radius 0 (unsmoothed) is added below
radii    <- c(300, 600, 1200, 2400, 4800)

### Fill NA holes inside the extent (NA patches that do not touch the extent
### edge) before smoothing. Unfilled, they are impassable in Circuitscape.
### NA at the extent edge (ocean, beyond the prediction area) is left as is.
fill_holes <- TRUE
stopifnot(max(radii) < buffer_m)

### Resistance transforms, both bounded 1-100. Applied after smoothing, on the
### fixed 0-1 suitability scale (not min-max rescaled per surface), so every
### scale shares the same mapping from suitability to resistance.
suit_transforms <- list(
  lin = function(s) 1 + 99 * (1 - s),
  exp = function(s) 100^(1 - s)
)

### Circuitscape options, written into every INI
cs_opts <- list(
  solver                        = "cholmod",
  connect_four_neighbors_only   = "False",  # 8 neighbors
  connect_using_avg_resistances = "True"    # Circuitscape.jl default is False
)

overwrite <- FALSE   # FALSE = skip surfaces and INIs that already exist

### Helpers

read_sites <- function(target_crs) {
  s <- read.csv(sites_csv, stringsAsFactors = FALSE)
  need <- c("location_ID", "county", "lat", "lon", "n_sequenced")
  miss <- setdiff(need, names(s))
  if (length(miss)) stop("sites file is missing: ", paste(miss, collapse = ", "))
  s$cluster <- s$county
  v <- vect(s, geom = c("lon", "lat"), crs = "EPSG:4326", keepgeom = TRUE)
  v <- project(v, target_crs)
  xy <- crds(v)
  s$x <- xy[, 1]
  s$y <- xy[, 2]
  s
}

### Sampling bounding box plus buffer, snapped outward to the raster grid.
study_extent <- function(r, sites, buffer = buffer_m) {
  e <- ext(min(sites$x) - buffer, max(sites$x) + buffer,
           min(sites$y) - buffer, max(sites$y) + buffer)
  er <- ext(r)
  if (e$xmin < er$xmin || e$xmax > er$xmax || e$ymin < er$ymin || e$ymax > er$ymax) {
    warning("buffered extent runs past the raster edge; it will be clipped")
  }
  ext(crop(r, e, snap = "out"))
}

read_suit <- function() {
  r <- rast(suit_file)
  r <- r[[suit_layer]]
  names(r) <- "suit"
  r
}

### Interior NA holes: NA patches (8-connected) that do not touch the extent
### edge. Returns a raster of patch IDs, NA elsewhere.
interior_na <- function(x) {
  p <- patches(ifel(is.na(x), 1, NA), directions = 8)
  edge <- unique(c(cellFromRowCol(p, 1, 1:ncol(p)), cellFromRowCol(p, nrow(p), 1:ncol(p)),
                   cellFromRowCol(p, 1:nrow(p), 1), cellFromRowCol(p, 1:nrow(p), ncol(p))))
  edge_ids <- unique(na.omit(p[edge][, 1]))
  if (length(edge_ids)) p <- mask(p, p, maskvalues = edge_ids)
  p
}

### Fill interior holes by repeated 3 x 3 focal means of the surrounding valid
### cells, working in from the hole edge. Edge-connected NA stays NA.
fill_interior_na <- function(x, max_iter = 2000) {
  holes <- interior_na(x)
  is_hole <- !is.na(holes)
  n <- sum(values(is_hole, mat = FALSE))
  if (n == 0) return(list(r = x, holes = holes, n_cells = 0, n_holes = 0, iterations = 0))
  y <- x
  it <- 0
  repeat {
    left <- sum(values(is.na(y) & is_hole, mat = FALSE))
    if (left == 0) break
    it <- it + 1
    if (it > max_iter) stop("hole filling did not finish in ", max_iter, " passes")
    f <- focal(y, w = 3, fun = "mean", na.rm = TRUE, na.policy = "only")
    y <- cover(y, mask(f, is_hole, maskvalues = FALSE))
  }
  list(r = y, holes = holes, n_cells = n,
       n_holes = length(unique(na.omit(values(holes, mat = FALSE)))), iterations = it)
}

### Circular window as a 0/1 matrix.
circ_window <- function(r, radius) {
  w <- focalMat(r, radius, type = "circle")
  (w > 0) * 1
}

### Mean within a circular window, ignoring NA cells inside the window.
### Computed as sum / count so window cells outside the circle (weight 0)
### never enter the mean. NA cells stay NA.
focal_mean <- function(x, radius) {
  if (radius == 0) return(x)
  w   <- circ_window(x, radius)
  num <- focal(x, w, fun = "sum", na.rm = TRUE)
  ok  <- ifel(is.na(x), 0, 1)
  den <- focal(ok, w, fun = "sum", na.rm = TRUE)
  m   <- num / den
  mask(m, x)
}

surface_name <- function(var, trans, radius) {
  if (is.na(trans)) return(var)
  sprintf("%s_%s_r%d", var, trans, radius)
}

write_asc <- function(x, f, integer = FALSE) {
  writeRaster(x, f, filetype = "AAIGrid", NAflag = -9999,
              datatype = if (integer) "INT4S" else "FLT4S",
              gdal = c("DECIMAL_PRECISION=6"), overwrite = TRUE)
  aux <- paste0(f, ".aux.xml")
  if (file.exists(aux)) file.remove(aux)
  invisible(f)
}

write_ini <- function(name, habitat_file, point_file) {
  f <- file.path(ini_dir, paste0(name, ".ini"))
  lines <- c(
    "[Circuitscape mode]",
    "data_type = raster",
    "scenario = pairwise",
    "",
    "[Habitat raster or graph]",
    paste("habitat_file =", normalizePath(habitat_file)),
    "habitat_map_is_resistances = True",
    "",
    "[Connection scheme for raster habitat data]",
    paste("connect_four_neighbors_only =", cs_opts$connect_four_neighbors_only),
    paste("connect_using_avg_resistances =", cs_opts$connect_using_avg_resistances),
    "",
    "[Options for pairwise and one-to-all and all-to-one modes]",
    paste("point_file =", normalizePath(point_file)),
    "use_included_pairs = False",
    "",
    "[Short circuit regions (aka polygons)]",
    "use_polygons = False",
    "",
    "[Mask file]",
    "use_mask = False",
    "",
    "[Calculation options]",
    paste("solver =", cs_opts$solver),
    "parallelize = False",
    "",
    "[Output options]",
    paste("output_file =", file.path(normalizePath(out_dir), paste0(name, ".out"))),
    "write_cur_maps = False",
    "write_volt_maps = False",
    "",
    "[Logging Options]",
    "log_level = INFO",
    "suppress_messages = False"
  )
  writeLines(lines, f)
  invisible(f)
}

### Circuitscape pairwise output: first row is 0 then node IDs, first column is
### node IDs, -1 marks pairs that are not connected.
read_cs_out <- function(f) {
  m <- as.matrix(read.table(f))
  ids <- as.integer(m[1, -1])
  r <- m[-1, -1, drop = FALSE]
  rownames(r) <- colnames(r) <- as.character(ids)
  o <- order(ids)
  r[o, o, drop = FALSE]
}

### Stage
### One argument picks the stage: surfaces before Circuitscape.jl, matrices
### after it. warn = 1 prints each warning as it happens; without it, every
### warning inside a stage block would wait until the whole stage finished.

stage <- commandArgs(trailingOnly = TRUE)
if (length(stage) != 1 || !stage %in% c("surfaces", "matrices")) {
  stop("usage: Rscript circuitscape_resistance.R surfaces|matrices\n",
       "  surfaces  build resistance surfaces and INI files (before Circuitscape.jl)\n",
       "  matrices  collect Circuitscape output into matrices (after Circuitscape.jl)",
       call. = FALSE)
}
options(warn = 1)

### Stage: surfaces

if (stage == "surfaces") {

  ### Surfaces (13 with the default settings):
  ###   suit_<lin|exp>_r<radius>  suitability, smoothed with a circular
  ###                             moving-window mean and then transformed
  ###                             linearly or exponentially (2 transforms x 6
  ###                             radii, where radius 0 is unsmoothed)
  ###   flat                      every cell = 1, the resistance analogue of
  ###                             isolation by distance
  ###
  ### Interior holes in suitability are filled first (fill_holes above), and
  ### the filled cells are written to surfaces/filled_cells.tif. Every surface
  ### shares one mask, the cells with a suitability value, so every
  ### Circuitscape run solves over the same area.

  suit  <- read_suit()
  sites <- read_sites(crs(suit))
  e     <- study_extent(suit, sites)
  suit  <- crop(suit, e)

  if (fill_holes) {
    fh <- fill_interior_na(suit)
    cat(sprintf("Filled %s cells in %d interior NA holes (%d passes)\n",
                format(fh$n_cells, big.mark = ","), fh$n_holes, fh$iterations))
    if (fh$n_cells > 0) {
      filled <- mask(fh$r, fh$holes)
      names(filled) <- "filled_suitability"
      writeRaster(filled, file.path(surf_dir, "filled_cells.tif"), overwrite = TRUE)
    }
    suit <- fh$r
  }
  left <- sum(values(!is.na(interior_na(suit)), mat = FALSE))
  if (left > 0) cat(sprintf("WARNING: %d interior NA cells remain; they are impassable\n", left))
  valid <- !is.na(suit)

  rng <- minmax(suit)[, 1]
  if (rng[1] < 0 || rng[2] > 1) stop("suitability is outside 0-1: ", paste(round(rng, 3), collapse = " to "))

  ### Focal nodes
  ### Sites in the same cell share a node. Node IDs follow first appearance in
  ### the sites file.

  sites$cell <- cellFromXY(suit, cbind(sites$x, sites$y))
  if (anyNA(sites$cell)) stop("some sites fall outside the extent")
  on_na <- !values(valid, mat = FALSE)[sites$cell]
  if (any(on_na)) stop("sites on NA cells: ", paste(sites$location_ID[on_na], collapse = ", "))
  sites$node <- match(sites$cell, unique(sites$cell))
  write.csv(sites[, c("location_ID", "county", "cluster", "lat", "lon", "x", "y",
                      "n_sequenced", "cell", "node")],
            file.path(surf_dir, "site_nodes.csv"), row.names = FALSE)

  nodes <- rast(suit)
  nodes[sites$cell] <- sites$node
  node_file <- file.path(surf_dir, "nodes.asc")
  write_asc(nodes, node_file, integer = TRUE)
  cat(sprintf("%d sites -> %d nodes\n", nrow(sites), max(sites$node)))
  dup <- sites$node[duplicated(sites$node)]
  if (length(dup)) {
    cat("Sites sharing a node:\n")
    print(sites[sites$node %in% dup, c("location_ID", "node")], row.names = FALSE)
  }

  ### Surfaces

  scales <- c(0, radii)
  index  <- list()

  add_surface <- function(r, name, var, trans, radius) {
    f <- file.path(surf_dir, paste0(name, ".asc"))
    if (overwrite || !file.exists(f)) {
      r <- mask(r, valid, maskvalues = FALSE)
      mm <- minmax(r)[, 1]
      if (mm[1] < 1 - 1e-6 || mm[2] > 100 + 1e-6) stop(name, " is outside 1-100")
      write_asc(r, f)
    } else {
      r <- rast(f)
    }
    mm <- minmax(r)[, 1]
    write_ini(name, f, node_file)
    index[[name]] <<- data.frame(surface = name, variable = var, transform = trans,
                                 radius_m = radius, min = mm[1], max = mm[2],
                                 file = f)
  }

  for (rad in scales) {
    cat(sprintf("radius %5d m: ", rad))
    s_sm <- focal_mean(suit, rad)
    for (tn in names(suit_transforms)) {
      add_surface(suit_transforms[[tn]](s_sm), surface_name("suit", tn, rad), "suit", tn, rad)
    }
    if (rad > 0) cat(sprintf("window %d cells\n", sum(circ_window(suit, rad)))) else cat("unsmoothed\n")
  }

  add_surface(mask(init(suit, 1), valid, maskvalues = FALSE), "flat", "flat", NA, NA)

  index <- do.call(rbind, index)
  rownames(index) <- NULL
  write.csv(index, file.path(surf_dir, "surfaces.csv"), row.names = FALSE)

  ### Multi-layer copy of every surface for viewing in GIS software;
  ### Circuitscape does not read it
  stk <- rast(index$file)
  names(stk) <- index$surface
  writeRaster(stk, file.path(surf_dir, "surfaces_stack.tif"), overwrite = TRUE)

  cat(sprintf("\n%d surfaces and INIs written to\n  %s\n  %s\n", nrow(index), surf_dir, ini_dir))
  cat(sprintf("Next: CS_BUFFER_KM=%g julia circuitscape_pairwise_resistance.jl\n", buffer_km))

}

### Stage: matrices

if (stage == "matrices") {

  ### Builds:
  ###   matrices/site_pairs.csv               one row per pair of localities,
  ###                                         one column per surface
  ###   matrices/individual_pairs.csv         one row per pair of individuals
  ###   matrices/individuals.csv              locality-based individual IDs,
  ###                                         in locality order
  ###   matrices/resistance_matrices.rds      locality and individual matrices
  ###                                         as R objects
  ###   matrices/surface_summary.csv          summary statistics for each
  ###                                         surface
  ###
  ### Individual IDs are locality-based (<location_ID>_<k>). Individuals at one
  ### locality share every resistance value, so lining them up with the genomic
  ### data needs only the mapping from sample ID to location_ID, which
  ### mlpe_landscape_models.R does.

  surfaces <- read.csv(file.path(surf_dir, "surfaces.csv"), stringsAsFactors = FALSE)
  sites    <- read.csv(file.path(surf_dir, "site_nodes.csv"), stringsAsFactors = FALSE)
  n_nodes  <- max(sites$node)
  site_ids <- sites$location_ID

  ### Read Circuitscape output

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

  ### Distances and pair tables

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

  ### Summary statistics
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

  ### Write

  write.csv(site_pairs, file.path(mat_dir, "site_pairs.csv"), row.names = FALSE)
  write.csv(ind_pairs,  file.path(mat_dir, "individual_pairs.csv"), row.names = FALSE)
  write.csv(ind,        file.path(mat_dir, "individuals.csv"), row.names = FALSE)
  write.csv(summ,       file.path(mat_dir, "surface_summary.csv"), row.names = FALSE)
  saveRDS(list(sites = sites, individuals = ind, surfaces = surfaces[surfaces$surface %in% done, ],
               euclid_site_km = euclid, site = site_mats, individual = ind_mats),
          file.path(mat_dir, "resistance_matrices.rds"))
  cat("Wrote site_pairs.csv, individual_pairs.csv, individuals.csv,",
      "surface_summary.csv, and resistance_matrices.rds to", mat_dir, "\n")

}
