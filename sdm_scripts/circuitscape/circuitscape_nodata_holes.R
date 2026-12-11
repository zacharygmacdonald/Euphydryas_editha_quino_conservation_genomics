### Sorts the cells with no suitability value inside the Circuitscape extent
### into two kinds:
###   edge      areas touching the edge of the extent (ocean, or beyond the
###             prediction area), which are left as they are
###   interior  holes surrounded by cells with values, which Circuitscape
###             treats as impassable unless they are filled (fill_holes in
###             cs_common.R)
### Reports the size of each hole, its land cover class, and its distance to
### each locality, and writes check/interior_na_holes.tif to look at in QGIS.
###
### Shared settings and functions are in circuitscape/cs_common.R. Set
### QUINO_SDM to the folder above circuitscape/; it defaults to the current
### directory.

source(file.path(Sys.getenv("QUINO_SDM", "."),
                 "circuitscape", "cs_common.R"))

suit  <- read_suit()
sites <- read_sites(crs(suit))
suit  <- crop(suit, study_extent(suit, sites))

holes <- interior_na(suit)
hv    <- values(holes, mat = FALSE)
n_na  <- sum(is.na(values(suit, mat = FALSE)))
n_int <- sum(!is.na(hv))
cat(sprintf("NA cells: %s total | %s at the edge | %s in interior holes\n",
            format(n_na, big.mark = ","), format(n_na - n_int, big.mark = ","),
            format(n_int, big.mark = ",")))

if (n_int == 0) {
  cat("No interior holes.\n")
} else {
  sz <- as.integer(table(hv))
  cat(sprintf("%d interior holes; size in cells: median %g, max %d; holes of 1 cell: %d\n",
              length(sz), median(sz), max(sz), sum(sz == 1)))

  lc_file <- file.path(proj_dir, "predictors", "landcover.tif")
  if (file.exists(lc_file)) {
    lc <- crop(rast(lc_file)[[1]], suit)
    cat("\nLandcover class of interior hole cells:\n")
    print(table(landcover = values(mask(lc, holes), mat = FALSE), useNA = "no"))
  }

  hc <- which(!is.na(hv))
  hx <- xFromCell(suit, hc)
  hy <- yFromCell(suit, hc)
  d  <- sapply(seq_len(nrow(sites)), function(i)
    min(sqrt((hx - sites$x[i])^2 + (hy - sites$y[i])^2)))
  cat("\nNearest interior hole to each site (km):\n")
  print(setNames(round(d / 1000, 2), sites$location_ID))

  writeRaster(holes, file.path(check_dir, "interior_na_holes.tif"), overwrite = TRUE)
  cat("\nWrote", file.path(check_dir, "interior_na_holes.tif"), "\n")
  cat("resistance_surfaces.R fills these when fill_holes = TRUE (the default).\n")
}
