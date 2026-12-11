### Author: Kentaro Matsunaga (kenmat@g.ucla.edu)
### Claude (Anthropic) was used to standardize and format this script.

### Builds every resistance surface, the grid of focal nodes, and one
### Circuitscape INI file per surface.
###
### Surfaces (13 with the default settings):
###   suit_<lin|exp>_r<radius>  suitability, smoothed with a circular
###                             moving-window mean and then transformed
###                             linearly or exponentially (2 transforms x 6
###                             radii, where radius 0 is unsmoothed)
###   flat                      every cell = 1, the resistance analogue of
###                             isolation by distance
###
### Interior holes in suitability are filled first (fill_holes in
### cs_common.R), and the filled cells are written to surfaces/filled_cells.tif.
### Every surface shares one mask, the cells with a suitability value, so
### every Circuitscape run solves over the same area.
###
### Shared settings and functions are in circuitscape/cs_common.R. Set
### QUINO_SDM to the folder above circuitscape/; it defaults to the current
### directory.

source(file.path(Sys.getenv("QUINO_SDM", "."),
                 "circuitscape", "cs_common.R"))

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

### ---- focal nodes -----------------------------------------------------------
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

### ---- surfaces --------------------------------------------------------------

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

### Quick-look stack for QGIS (not used by Circuitscape)
stk <- rast(index$file)
names(stk) <- index$surface
writeRaster(stk, file.path(surf_dir, "surfaces_stack.tif"), overwrite = TRUE)

cat(sprintf("\n%d surfaces and INIs written to\n  %s\n  %s\n", nrow(index), surf_dir, ini_dir))
cat("Next: julia circuitscape/circuitscape_pairwise_resistance.jl", run_dir, "\n")
