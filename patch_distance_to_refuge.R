###  patch_distance_to_refuge.R. Great-circle distance from the northernmost SDM occurrence
### record to the Gabilan Range refuge patch.
### TWO PREMISES OF THE REQUEST DO NOT HOLD, and the output says so rather than
### quietly substituting something:
###   1. The occurrence set used to fit the SDM is GBIF ONLY. There is no USFWS
###      file and no sequenced-locality augmentation anywhere in
###      sdm/ccgp/occurrences/ or in the SDM scripts. The modelled set is
###      occ_modelled.rds, filtered to the species, with year_min 1991.
###   2. That set carries no record ID and no source column: only
###      accepted_name, longitude, latitude and year. An identifier is
###      recovered where possible by matching coordinates back to the raw
###      ccgp_occurrences.csv, which does carry gbifID, and the match is
###      reported as exact or absent rather than assumed.
### THE SDM IS SPECIES-WIDE. It was fitted for Occidryas editha, not for the
### quino subspecies, so its northernmost record is in Oregon and roughly a
### thousand kilometres from the patch. Two quino-relevant alternatives are
### reported beside it, the northernmost record within California and the
### northernmost sequenced locality, so the right one can be chosen.
### DISTANCES are great-circle on a sphere of radius 6371.0088 km, both to the
### patch centroid and to the nearest patch cell centre.
### Usage: Rscript patch_distance_to_refuge.R OUT_FILE

suppressPackageStartupMessages(library(terra))
BASE <- Sys.getenv("BASE", "..")
SDM_DIR <- Sys.getenv("SDM_DIR", "../sdm")
args <- commandArgs(trailingOnly = TRUE)
OUT  <- if (length(args) >= 1) args[1] else file.path(BASE, "outputs/v2/patch_distance/patch_distance.txt")
dir.create(dirname(OUT), recursive = TRUE, showWarnings = FALSE)

OCC <- file.path(SDM_DIR, "ccgp/occurrences/occ_modelled.rds")
RAW <- file.path(SDM_DIR, "ccgp/occurrences/ccgp_occurrences.csv")
REFUGIA <- file.path(BASE, "data/future_refugia_Ken/refugia_TSS_futures_mess0.tif")
SPECIES <- "Occidryas editha"
MINCELL <- 3

hav <- function(la1, lo1, la2, lo2) {
  R <- 6371.0088; t <- pi/180
  a <- sin((la2-la1)*t/2)^2 + cos(la1*t)*cos(la2*t)*sin((lo2-lo1)*t/2)^2
  2*R*asin(pmin(1, sqrt(a)))
}

o <- readRDS(OCC)
e <- as.data.frame(o[o$accepted_name == SPECIES, ])
names(e)[names(e) == "decimalLatitude"] <- "lat"
names(e)[names(e) == "decimalLongitude"] <- "lon"

### the patch
r <- rast(REFUGIA); b <- classify(r, cbind(0, NA)); b[b != 1] <- NA
pt <- patches(b, directions = 8, zeroAsNA = TRUE)
fr <- freq(pt); fr <- fr[fr$count >= MINCELL, ]
kp <- pt; kp[kp != fr$value[which.max(fr$count)]] <- NA
xy <- as.data.frame(kp, xy = TRUE, na.rm = TRUE)
cells <- crds(terra::project(vect(xy[, c("x","y")], geom = c("x","y"), crs = crs(r)), "EPSG:4326"))
cen <- crds(terra::project(vect(data.frame(x = mean(xy$x), y = mean(xy$y)),
                                geom = c("x","y"), crs = crs(r)), "EPSG:4326"))
clon <- cen[1]; clat <- cen[2]

### identifier, recovered by coordinate match where possible
find_id <- function(lat, lon) {
  if (!file.exists(RAW)) return(c(id = "no raw file", src = "unknown"))
  g <- read.csv(RAW, stringsAsFactors = FALSE)
  g <- g[!is.na(g$decimalLatitude) & !is.na(g$decimalLongitude), ]
  d <- abs(g$decimalLatitude - lat) + abs(g$decimalLongitude - lon)
  i <- which(d < 1e-6)
  if (!length(i)) return(c(id = "no exact coordinate match in ccgp_occurrences.csv",
                           src = "GBIF (modelled set carries no ID)"))
  c(id = paste(unique(g$gbifID[i]), collapse = ";"),
    src = paste(unique(na.omit(c(g$institutionCode[i], g$basisOfRecord[i]))), collapse = "; "))
}

report <- function(lbl, g) {
  i <- which.max(g$lat); rec <- g[i, ]
  idsrc <- find_id(rec$lat, rec$lon)
  dcen <- hav(rec$lat, rec$lon, clat, clon)
  dnear <- min(hav(rec$lat, rec$lon, cells[,2], cells[,1]))
  k <- which.min(hav(rec$lat, rec$lon, cells[,2], cells[,1]))
  list(lbl = lbl, n = nrow(g), lat = rec$lat, lon = rec$lon, year = rec$year,
       id = idsrc[["id"]], src = idsrc[["src"]], dcen = dcen, dnear = dnear,
       nlat = cells[k,2], nlon = cells[k,1])
}

sets <- list(
  report("SDM occurrence set, all records", e),
  report("same, restricted to California (lat < 42)", e[e$lat < 42, ]))
### the sequenced localities, for comparison
md <- read.csv(file.path(BASE, "Euphydryas_metadata_vcf_order.csv"),
               stringsAsFactors = FALSE)
lc <- names(md)[grepl("^location_ID", names(md))][1]
### the comparison is to the sequenced QUINO localities, so the metadata is cut
### to the same 59 individuals every other script uses: a location_ID beginning
### with Q, and not excluded. Reading the whole file would bring in the
### statewide Euphydryas samples and put the northernmost locality in Modoc
### County, which is a different question from the one being asked.
md <- md[grepl("^Q", md[[lc]]) & toupper(md$exclude) != "TRUE", ]
if (!nrow(md)) stop("no Quino individuals found in the metadata")
sq <- unique(data.frame(lat = md$lat, lon = md$lon, year = NA,
                        id = md[[lc]], stringsAsFactors = FALSE))
sq2 <- sq[which.max(sq$lat), ]
dq_cen <- hav(sq2$lat, sq2$lon, clat, clon)
dq_near <- min(hav(sq2$lat, sq2$lon, cells[,2], cells[,1]))

r10 <- function(x) round(x/10)*10
con <- file(OUT, "w")
wr <- function(...) cat(..., "\n", sep = "", file = con)
wr("Distance from the northernmost occurrence record to the Gabilan Range refuge patch")
wr("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M"), " by patch_distance_to_refuge.R")
wr("")
wr("TWO PREMISES OF THE REQUEST DO NOT HOLD")
wr("  1. The SDM occurrence set is GBIF ONLY. There is no USFWS file and no")
wr("     sequenced-locality augmentation in sdm/ccgp/occurrences/ or in the SDM")
wr("     scripts. The set is occ_modelled.rds filtered to ", SPECIES, ", year_min 1991.")
wr("  2. It carries no record ID and no source column, only name, lon, lat, year.")
wr("     An identifier is recovered below by matching coordinates to the raw")
wr("     ccgp_occurrences.csv where an exact match exists.")
wr("  The SDM is also species-wide, not quino-specific, so its northernmost record")
wr("  is in Oregon. Quino-relevant alternatives follow.")
wr("")
wr("2. THE PATCH")
wr("  cells                 ", nrow(xy), " (", sprintf("%.1f", nrow(xy)*prod(res(r))/1e6), " km2)")
wr("  centroid lat, lon     ", sprintf("%.5f, %.5f", clat, clon))
wr("")
for (s in sets) {
  wr("1. NORTHERNMOST RECORD, ", s$lbl, " (n = ", s$n, ")")
  wr("  latitude, longitude   ", sprintf("%.5f, %.5f", s$lat, s$lon))
  wr("  year                  ", s$year)
  wr("  identifier            ", s$id)
  wr("  source                ", s$src)
  wr("3. DISTANCE")
  wr("  to the patch centroid ", sprintf("%.1f km", s$dcen), "   rounded to 10 km: ", r10(s$dcen), " km")
  wr("  to the nearest cell   ", sprintf("%.1f km", s$dnear), "   rounded to 10 km: ", r10(s$dnear), " km")
  wr("  nearest cell at       ", sprintf("%.5f, %.5f", s$nlat, s$nlon))
  wr("")
}
wr("FOR COMPARISON, the northernmost SEQUENCED locality")
wr("  locality              ", sq2$id)
wr("  latitude, longitude   ", sprintf("%.5f, %.5f", sq2$lat, sq2$lon))
wr("  to the patch centroid ", sprintf("%.1f km", dq_cen), "   rounded to 10 km: ", r10(dq_cen), " km")
wr("  to the nearest cell   ", sprintf("%.1f km", dq_near), "   rounded to 10 km: ", r10(dq_near), " km")
wr("")
wr("Great-circle distances, sphere of radius 6371.0088 km.")
close(con)
cat(readLines(OUT), sep = "\n"); cat("\n\nWrote ", OUT, "\n", sep = "")
