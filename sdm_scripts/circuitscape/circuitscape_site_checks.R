### Checks to run before building any resistance surface:
###   1. which sampling localities fall in the same 300-m cell, since they
###      become one Circuitscape node
###   2. that no locality sits on a cell with no suitability value
###   3. that suitability has values south of the US-Mexico border inside the
###      buffer
### Writes to circuitscape/check/.
###
### Shared settings and functions are in circuitscape/cs_common.R. Set
### QUINO_SDM to the folder above circuitscape/; it defaults to the current
### directory.

source(file.path(Sys.getenv("QUINO_SDM", "."),
                 "circuitscape", "cs_common.R"))

cat("Suitability file:", suit_file, "\n")
cat("  layers:", paste(names(rast(suit_file)), collapse = ", "),
    "| using layer", suit_layer, "\n")

suit  <- read_suit()
sites <- read_sites(crs(suit))
e     <- study_extent(suit, sites)
suit  <- crop(suit, e)
cat(sprintf("\nExtent: %d x %d cells (%.0f x %.0f km), %s cells\n",
            ncol(suit), nrow(suit), ncol(suit) * res(suit)[1] / 1000,
            nrow(suit) * res(suit)[2] / 1000, format(ncell(suit), big.mark = ",")))

rng <- minmax(suit)[, 1]
cat(sprintf("Suitability range in extent: %.3f to %.3f\n", rng[1], rng[2]))
if (rng[1] < 0 || rng[2] > 1) cat("WARNING: suitability is outside 0-1; transforms assume 0-1\n")

### ---- 1 and 2: site cells -------------------------------------------------

sites$cell      <- cellFromXY(suit, cbind(sites$x, sites$y))
sites$suit      <- suit[sites$cell][, 1]
sites$n_in_cell <- ave(sites$cell, sites$cell, FUN = length)

d <- as.matrix(dist(cbind(sites$x, sites$y)))
diag(d) <- Inf
sites$nn_m    <- round(apply(d, 1, min))
sites$nn_site <- sites$location_ID[apply(d, 1, which.min)]
sites$km_to_border <- round(km_to_border(sites$lat, sites$lon), 1)

shared <- sites[sites$n_in_cell > 1, c("location_ID", "cell", "n_sequenced", "nn_m", "nn_site")]
cat("\nSites sharing a 300 m cell:", if (nrow(shared)) "" else "none", "\n")
if (nrow(shared)) print(shared[order(shared$cell), ], row.names = FALSE)
cat(sprintf("-> %d sites will become %d nodes\n", nrow(sites), length(unique(sites$cell))))

na_sites <- sites[is.na(sites$suit), ]
cat("\nSites on an NA cell:", if (nrow(na_sites)) "" else "none", "\n")
if (nrow(na_sites)) print(na_sites[, c("location_ID", "lat", "lon")], row.names = FALSE)

write.csv(sites[, c("location_ID", "county", "lat", "lon", "x", "y", "n_sequenced",
                    "cell", "n_in_cell", "nn_m", "nn_site", "km_to_border", "suit")],
          file.path(check_dir, "site_checks.csv"), row.names = FALSE)

### ---- 3: coverage, including south of the border -------------------------

xy    <- crds(suit, na.rm = FALSE)
ll    <- crds(project(vect(xy, crs = crs(suit)), "EPSG:4326"))
south <- ll[, 2] < border_lat(ll[, 1])
sv    <- values(suit, mat = FALSE)

cov <- data.frame(
  region   = c("whole extent", "south of border", "north of border"),
  cells    = c(length(sv), sum(south), sum(!south)),
  na_share = round(c(mean(is.na(sv)), mean(is.na(sv[south])), mean(is.na(sv[!south]))), 4)
)
cat("\nSuitability coverage:\n")
print(cov, row.names = FALSE)
write.csv(cov, file.path(check_dir, "coverage.csv"), row.names = FALSE)

### ---- map -----------------------------------------------------------------

png(file.path(check_dir, "extent_check.png"), width = 1400, height = 1800, res = 150)
plot(suit, main = "Suitability in the Circuitscape extent (white = NA)",
     col = hcl.colors(50, "YlGnBu", rev = TRUE))
bl <- cbind(seq(-118, -115, by = 0.01), border_lat(seq(-118, -115, by = 0.01)))
lines(project(vect(bl, type = "lines", crs = "EPSG:4326"), crs(suit)),
      col = "red", lwd = 2, lty = 2)
points(sites$x, sites$y, pch = 21, bg = "orange", cex = 1.2)
text(sites$x, sites$y, sites$location_ID, pos = 4, cex = 0.6)
dev.off()

cat("\nWrote site_checks.csv, coverage.csv, extent_check.png to", check_dir, "\n")
if (nrow(na_sites)) cat("Fix the NA sites before running resistance_surfaces.R.\n") else cat("Next: resistance_surfaces.R with the same CS_BUFFER_KM\n")
