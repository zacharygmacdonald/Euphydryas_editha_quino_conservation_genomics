### Author: Zachary G. MacDonald (zmacdona@ucr.edu)
### Claude (Anthropic) was used to standardize and format this script.

################################################################################
### EUPHYDRYAS EDITHA QUINO FIGURE 1 MAP
### Satellite imagery, Euphydryas editha GBIF records, USFWS Quino records,
### and the sequenced individuals coloured by elevation as in the PCA figure
################################################################################

library(terra)
library(data.table)

### The folder holding the analysis tree that the paths below are relative to.
### Set QUINO_DATA to that folder, or run with it as the working directory.
DATA <- Sys.getenv("QUINO_DATA", ".")
setwd(DATA)

PCA_CSV   <- "Euphydryas/quino/results/quino_PCA.csv"     ### written by the PCA script
CLUST_CSV <- "Euphydryas/quino/results/quino_PC_clusters.csv"   ### the five PCA subgroups, same script
USFWS_CSV <- "Euphydryas/quino/USWFS_occurrences_quino.csv"
GBIF_DIR  <- "Euphydryas/GBIF"
GBIF_CSV  <- file.path(GBIF_DIR, "Euphydryas_editha_gbif.csv")  ### same file as the SDM script
SDM_TIF   <- "Euphydryas/quino/full_host_random_present.tif"   ### present-day suitability, from the species distribution modelling
SPATIAL_DIR <- Sys.getenv("QUINO_SPATIAL", file.path(DATA, "spatial"))   ### state and country outlines, and the cached satellite imagery
CA_SHP    <- file.path(SPATIAL_DIR, "ca_state_boundary/CA_State_TIGER2016.shp")
STATES    <- file.path(SPATIAL_DIR, "Natural_Earth_data/ne_10m_admin_1_states_provinces/ne_10m_admin_1_states_provinces.shp")
map_dir   <- "Euphydryas/quino/figures/map"
dir.create(map_dir, recursive=TRUE, showWarnings=FALSE)
dir.create(GBIF_DIR, recursive=TRUE, showWarnings=FALSE)

TAXON     <- "Euphydryas editha"
COORD_UNC <- 300      ### metres, GBIF coordinate uncertainty

### Figure projection: NAD83 / California Albers, the projection of the species distribution model layers
custom_projection <- "EPSG:3310"

### PCA subgroup outlines: convex hull of each subgroup, buffered by 5 km
clust_buffer_m <- 5000
clust_col      <- "white"
clust_lwd      <- 1.5

### Map extent: sequenced individuals, minimum convex polygon buffered by 50 km
extent_buffer_m <- 50000

### Figure height, the same as the PCA figure
fig_height <- 5.8

### Satellite zoom; the cache filename carries it and the projection, so changing
### either forces a new download
sat_zoom        <- 10
satellite_cache <- file.path(map_dir, sprintf("satellite_background_zoom%d_3310.tif", sat_zoom))

### Satellite imagery brightened by 15% on every figure, capped at full brightness;
### the cached imagery itself is left unchanged
SAT_BRIGHTEN    <- 1.15

### Elevation colours, identical to the PCA figure
RAMP <- colorRampPalette(c("#C57B57", "#E0C097", "#A9B7C0", "#5B7C99"))
NCOL <- 100

### Suitability colours, as in the SDM script
suit_cols <- hcl.colors(100, "Greens", rev=TRUE)

gbif_col  <- "forestgreen"
usfws_col <- "maroon"

### Second satellite figure: USFWS records coloured by years since a Quino was
### last recorded at that location, counted back from REF_YEAR; chartreuse (newest) to red (oldest)
REF_YEAR    <- 2026
since_brks  <- c(-Inf, 5, 10, 15, 20, Inf)
### Labels built from the breaks in plain ASCII, since pdf() cannot draw an en dash
### or the less-than-or-equal sign; the legend draws that sign with plotmath
nb          <- length(since_brks) - 1
since_labs  <- c(paste("<=", since_brks[2]),
                 paste0(since_brks[2:(nb - 1)] + 1, "-", since_brks[3:nb]),
                 paste(">", since_brks[nb]))
since_leg   <- c(list(bquote("" <= .(since_brks[2]))), as.list(since_labs[-1]))
since_alpha <- 0.7   ### transparency of the year colours, to tone them down
since_cols  <- adjustcolor(colorRampPalette(c("chartreuse", "red"))(length(since_labs)),
                           alpha.f=since_alpha)   ### newest to oldest
rec_cex   <- 0.45   ### record points, on the map and in the legend
rec_lwd   <- 0.5    ### white outline around record points
since_lwd <- 0.1    ### grey outline of the class points in the years-since legend
since_halo_cex <- 0.55   ### white disc drawn under each record point, years-since figure only

### figure_common.R holds save_fig, which writes every figure as a PDF and a
### JPEG, and sits beside this script.
SCRIPT_DIR <- local({
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(sub("^--file=", "", a[1])) else "local_r_scripts"
})
source(file.path(Sys.getenv("SCRIPT_DIR", SCRIPT_DIR), "figure_common.R"))

### Every map is written with and without its scale bar; the second copy carries
### "_no_scalebar" in its name. The draw functions check show_sbar
show_sbar <- TRUE
save_both <- function(path_no_ext, width, height, draw) {
  for (sb in c(TRUE, FALSE)) {
    show_sbar <<- sb
    save_fig(paste0(path_no_ext, if (sb) "" else "_no_scalebar"), width, height, draw)
  }
  show_sbar <<- TRUE
  invisible(path_no_ext)
}


################################################################################
### SEQUENCED INDIVIDUALS, COLOURED BY ELEVATION AS IN THE PCA
################################################################################

quino_seq <- fread(PCA_CSV)
cat("Sequenced individuals:", nrow(quino_seq), "\n")

elev_rng <- range(quino_seq$elev, na.rm=TRUE)
pal      <- RAMP(NCOL)
quino_seq$col <- pal[cut(quino_seq$elev,
                         breaks=seq(elev_rng[1], elev_rng[2], length.out=NCOL + 1),
                         include.lowest=TRUE, labels=FALSE)]

### Drawn low to high, so higher localities sit on top where points crowd
quino_seq <- quino_seq[order(elev)]

quino_seq.sp   <- vect(quino_seq, geom=c("lon", "lat"), crs="EPSG:4326", keepgeom=FALSE)
quino_seq_proj <- project(quino_seq.sp, custom_projection)


################################################################################
### PCA SUBGROUP OUTLINES
################################################################################

quino_clust <- fread(CLUST_CSV)
quino_seq_proj$cluster <- quino_clust$cluster[match(quino_seq_proj$sample, quino_clust$sample)]
if (anyNA(quino_seq_proj$cluster)) stop("sequenced individuals missing from the cluster file")
print(table(quino_seq_proj$cluster))

### A subgroup at one locality has a single point as its hull, so the buffer
### gives a 5 km circle; two localities give a buffered line
clust_hulls <- do.call(rbind, lapply(sort(unique(quino_seq_proj$cluster)), function(k) {
  h <- buffer(convHull(quino_seq_proj[quino_seq_proj$cluster == k]), clust_buffer_m)
  h$cluster <- k
  h
}))


################################################################################
### FINAL MAP EXTENT = SEQUENCED INDIVIDUALS + 50 KM
################################################################################

map_extent_polygon_proj <- buffer(convHull(quino_seq_proj), extent_buffer_m)
map_extent_proj         <- ext(map_extent_polygon_proj)

### Figure aspect ratio
fact <- (map_extent_proj[4] - map_extent_proj[3]) / (map_extent_proj[2] - map_extent_proj[1])


################################################################################
### GBIF RECORDS, COORDINATE UNCERTAINTY 300 M OR LESS
### The same download as the SDM script. occ_download needs GBIF_USER, GBIF_PWD
### and GBIF_EMAIL in ~/.Renviron, and is skipped when the file is on disk.
################################################################################

key_file <- file.path(GBIF_DIR, "gbif_download_key.txt")

if (!file.exists(GBIF_CSV)) {
  library(rgbif)
  if (!file.exists(key_file)) {
    taxon_key <- name_backbone(name=TAXON, rank="species")$usageKey
    dl <- occ_download(
      pred("taxonKey", taxon_key),
      pred("hasCoordinate", TRUE),
      pred("hasGeospatialIssue", FALSE),
      pred_lte("coordinateUncertaintyInMeters", COORD_UNC),
      pred_not(pred("basisOfRecord", "FOSSIL_SPECIMEN")),
      format="SIMPLE_CSV")
    writeLines(as.character(dl), key_file)
    cat("GBIF download submitted. Key:", as.character(dl), "\n")
  }
  dl_key <- readLines(key_file)[1]
  occ_download_wait(dl_key)
  z <- occ_download_get(dl_key, path=GBIF_DIR, overwrite=TRUE)
  g <- as.data.table(occ_download_import(z))
  fwrite(g, GBIF_CSV)
  meta_dl <- occ_download_meta(dl_key)
  writeLines(c(paste("DOI:", meta_dl$doi),
               paste("downloaded:", Sys.Date()),
               paste("records:", nrow(g))),
             file.path(GBIF_DIR, "gbif_citation.txt"))
  cat("GBIF DOI:", meta_dl$doi, "\n")
}

editha_gbif <- fread(GBIF_CSV)

### Records with no uncertainty value pass the download filter, so they are dropped here
editha_gbif <- editha_gbif[!is.na(decimalLatitude) & !is.na(decimalLongitude) &
                             !is.na(coordinateUncertaintyInMeters) &
                             coordinateUncertaintyInMeters <= COORD_UNC]

editha_gbif.sp   <- vect(editha_gbif, geom=c("decimalLongitude", "decimalLatitude"),
                         crs="EPSG:4326", keepgeom=FALSE)
editha_gbif_proj <- crop(project(editha_gbif.sp, custom_projection), map_extent_proj)

cat("GBIF records within the map:", nrow(editha_gbif_proj), "\n")


################################################################################
### USFWS QUINO RECORDS
################################################################################

quino_usfws_raw <- fread(USFWS_CSV)

### Each record is stored as a 160 m diameter circle of 64 vertex rows, and the
### attribute columns do not stay with their vertices: they repeat in blocks,
### so rows 1 to N carry the attributes of records 1 to N, while record p's
### vertices are rows 64(p - 1) + 1 to 64p. Each record is rebuilt as its own
### attributes at the centre of its own circle. Both facts are checked.
N_VERT <- 64
N_REC  <- uniqueN(quino_usfws_raw$GlobalID)
if (nrow(quino_usfws_raw) != N_VERT * N_REC ||
    !all(quino_usfws_raw$GlobalID == rep(quino_usfws_raw$GlobalID[1:N_REC], N_VERT)))
  stop("USFWS file is not in the expected 64-vertex layout; check it before mapping")
quino_usfws_raw[, rec := (.I - 1) %/% N_VERT + 1]
centres <- quino_usfws_raw[, .(lon = mean(lon), lat = mean(lat),
                               diam_m = max(dist(cbind(
                                 (lon - mean(lon)) * 111320 * cos(mean(lat) * pi / 180),
                                 (lat - mean(lat)) * 110540)))), by = rec]
cat("USFWS records:", N_REC, "| circle diameters (m):",
    paste(round(range(centres$diam_m)), collapse = " to "), "\n")
quino_usfws <- cbind(quino_usfws_raw[1:N_REC, !c("lon", "lat", "rec")],
                     centres[, .(lon, lat)])
cat("Records per year:\n"); print(table(quino_usfws$Year))

### One point per location: records at the same circle centre share a location,
### and the location takes the year of its most recent record
quino_usfws[, loc_key := paste(round(lon, 5), round(lat, 5))]
usfws_loc <- quino_usfws[, .(lon = lon[1], lat = lat[1], last_year = max(Year)), by = loc_key]
usfws_loc[, years_since := REF_YEAR - last_year]
usfws_loc[, since_bin := cut(years_since, since_brks, labels = FALSE)]
### oldest drawn first, so the most recent sit on top where points crowd
usfws_loc <- usfws_loc[order(-years_since)]
cat("USFWS locations:", nrow(usfws_loc), "| years since last recorded:",
    paste(range(usfws_loc$years_since), collapse = " to "), "\n")
print(table(factor(since_labs[usfws_loc$since_bin], levels = since_labs)))

quino_usfws.sp   <- vect(usfws_loc, geom=c("lon", "lat"), crs="EPSG:4326", keepgeom=FALSE)
quino_usfws_proj <- crop(project(quino_usfws.sp, custom_projection), map_extent_proj)

cat("USFWS locations within the map:", nrow(quino_usfws_proj), "\n")


################################################################################
### STATE AND COUNTRY BOUNDARIES
################################################################################

states_provinces <- vect(STATES)
states_proj      <- crop(project(states_provinces, custom_projection), map_extent_proj)


################################################################################
### SATELLITE BACKGROUND  (cached)
################################################################################

if (file.exists(satellite_cache)) {
  
  cat("Loading cached satellite background\n")
  sat_proj <- rast(satellite_cache)
  
} else {
  
  if (!requireNamespace("maptiles", quietly=TRUE)) install.packages("maptiles")
  library(maptiles)
  
  map_extent_vect <- as.polygons(map_extent_proj, crs=custom_projection)
  map_extent_ll   <- project(map_extent_vect, "EPSG:4326")
  
  ### Extend source imagery 15% farther north
  sat_ext_ll    <- ext(map_extent_ll)
  lat_span      <- sat_ext_ll[4] - sat_ext_ll[3]
  sat_ext_ll[4] <- sat_ext_ll[4] + 0.15 * lat_span
  
  sat_download_ll <- as.polygons(sat_ext_ll, crs="EPSG:4326")
  
  sat_raw <- maptiles::get_tiles(sat_download_ll, provider="Esri.WorldImagery",
                                 crop=TRUE, zoom=sat_zoom)
  
  sat_proj <- project(sat_raw, custom_projection, method="bilinear")
  sat_proj <- crop(sat_proj, map_extent_proj)
  
  writeRaster(sat_proj, satellite_cache, overwrite=TRUE)
}

sat_plot <- clamp(sat_proj * SAT_BRIGHTEN, lower=0, upper=255, values=TRUE)

cat("Imagery credit, for the caption: Tiles (c) Esri - Source: Esri, i-cubed, USDA, USGS,",
    "AEX, GeoEye, Getmapping, Aerogrid, IGN, IGP, UPR-EGP, and the GIS User Community\n")


################################################################################
### THE SUITABILITY SURFACE FROM THE SPECIES DISTRIBUTION MODELLING, PROJECTED TO THE MAP
################################################################################

suit      <- rast(SDM_TIF)
### The suitability surface is already in EPSG:3310, the map's projection, so it is only
### cropped; it is reprojected only if it ever arrives in another projection
suit_proj <- if (same.crs(suit, custom_projection)) suit else
  project(suit, custom_projection, method="bilinear")
suit_proj <- crop(suit_proj, map_extent_proj)
suit_rng  <- as.numeric(global(suit_proj, "range", na.rm=TRUE))
cat("Suitability range within the map:", round(suit_rng, 3), "\n")


################################################################################
### POINTS, LEGEND AND SCALE BAR, SHARED BY BOTH FIGURES
################################################################################

### 10 km scale bar on the years-since figure
sb10_cex       <- 0.96   ### label size (terra default 0.8)
sb10_lwd       <- 3.12   ### line width (terra default 2)
sb10_halo      <- 1.5    ### white line halo: line drawn this much wider underneath (terra's is 1)
sb10_text_halo <- 0.1    ### white label halo, as a fraction of the size of a letter (terra's is 0.1)
sb10_adj_y     <- -0.54  ### label gap above the line, in label heights (more negative is farther)

since_leg_scale <- 0.85   ### the years-since legend, 85% of full size
since_leg_pt    <- 1.56   ### USFWS class points in that legend, 56% larger than the rest of it

### Legend for the years-since figure, in one white box at bottom left. Two
### blocks, each a left-justified header one row above its points:
### "Sequenced individuals" over three example points, the colours of the lowest,
### middle, and highest elevations (the colours are continuous, these are not
### classes), then "USFWS records (years ago)" over the classes in rows of three,
### read left to right. Returns the box like legend()$rect
draw_since_legend <- function() {
  usr <- par("usr")
  sc  <- since_leg_scale   ### shrinks text, points, and spacing together
  n   <- length(since_labs)
  bin_ncol <- 3
  ### legend() fills columns first, so the order is set to read across rows
  ord <- as.vector(matrix(c(seq_len(n), rep(NA, ceiling(n / bin_ncol) * bin_ncol - n)),
                          ncol=bin_ncol, byrow=TRUE))
  bin_lab  <- as.expression(lapply(ord, function(i) if (is.na(i)) "" else since_leg[[i]]))
  ### example elevations: both ends and the middle, coloured as the map points are
  ex_elev  <- c(elev_rng[1], mean(elev_rng), elev_rng[2])
  ex_col   <- pal[cut(ex_elev, breaks=seq(elev_rng[1], elev_rng[2], length.out=NCOL + 1),
                      include.lowest=TRUE, labels=FALSE)]
  ex_lab   <- paste(format(round(ex_elev), big.mark=","), "m")
  ### both blocks share column widths, so their columns line up
  col_w    <- max(strwidth(c(bin_lab, ex_lab), cex=sc))
  elev_args <- list(legend=ex_lab, pch=16, col=ex_col, pt.cex=1.2 * sc,
                    ncol=bin_ncol, x.intersp=0.6, text.width=col_w, bty="n", cex=sc)
  bin_args <- list(legend=bin_lab,
                   pch=ifelse(is.na(ord), NA, 21), col="grey20", pt.bg=since_cols[ord],
                   pt.lwd=since_lwd, pt.cex=rec_cex * sc * since_leg_pt, ncol=bin_ncol, x.intersp=0.6,
                   text.width=col_w, bty="n", cex=sc)
  ### classes at the bottom of the box
  b_h <- do.call(legend, c(list(x=usr[1], y=usr[4], plot=FALSE), bin_args))$rect$h
  b   <- do.call(legend, c(list(x=usr[1], y=usr[3] + b_h, plot=FALSE), bin_args))
  row_h <- max(b$text$y) - min(b$text$y)          ### spacing between the class rows
  ### headers left-justified at the left edge of the class points
  ### (legend() puts each point x.intersp character widths left of its text)
  hdr_x <- min(b$text$x) - bin_args$x.intersp * xinch(par("cin")[1]) * sc -
    xinch(par("cin")[2] * rec_cex * sc * since_leg_pt) / 4
  usfws_hdr_y <- max(b$text$y) + row_h
  ### elevation points a row and a half above the USFWS header, their header one row above
  e0     <- do.call(legend, c(list(x=usr[1], y=usr[4], plot=FALSE), elev_args))
  e_off  <- e0$rect$top - e0$text$y[1]            ### legend top above its row of text
  elev_y <- usfws_hdr_y + 1.5 * row_h
  seq_hdr_y <- elev_y + row_h
  top    <- seq_hdr_y + e_off
  ### box wide enough for the headers too, with the same right margin as the legend text
  usfws_lab <- "USFWS records (years ago)"
  seq_lab   <- "Sequenced individuals"
  w <- max(e0$rect$w, b$rect$w,
           hdr_x + max(strwidth(c(usfws_lab, seq_lab), cex=sc)) + xinch(par("cin")[1]) * sc - usr[1])
  h <- top - usr[3]
  rect(usr[1], usr[3], usr[1] + w, usr[3] + h, col="white", border="black")
  text(hdr_x, seq_hdr_y, seq_lab, adj=c(0, 0.5), cex=sc)
  do.call(legend, c(list(x=usr[1], y=elev_y + e_off), elev_args))
  text(hdr_x, usfws_hdr_y, usfws_lab, adj=c(0, 0.5), cex=sc)
  do.call(legend, c(list(x=usr[1], y=usr[3] + b_h), bin_args))
  list(left=usr[1], top=usr[3] + h, w=w, h=h)
}

draw_overlay <- function(by_since = FALSE) {
  
  ### Occurrence records; by_since colours USFWS records by years since last
  ### recorded, with small white halos, and leaves out the GBIF records
  if (!by_since) {
    plot(quino_usfws_proj, add=TRUE, pch=21, bg=usfws_col, col="white", lwd=rec_lwd, cex=rec_cex)
    plot(editha_gbif_proj, add=TRUE, pch=21, bg=gbif_col,  col="white", lwd=rec_lwd, cex=rec_cex)
  } else {
    ### all points in white first, then the smaller coloured points over them
    usfws_xy <- crds(quino_usfws_proj)
    points(usfws_xy, pch=16, col="white", cex=since_halo_cex)
    points(usfws_xy, pch=16, col=since_cols[quino_usfws_proj$since_bin], cex=rec_cex)
  }
  
  ### PCA subgroup outlines
  plot(clust_hulls, add=TRUE, border=clust_col, lwd=clust_lwd)
  
  ### Sequenced individuals
  plot(quino_seq_proj, add=TRUE, pch=16, col="white", cex=1.4)
  plot(quino_seq_proj, add=TRUE, pch=16, col=quino_seq_proj$col, cex=1.2)
  
  ### Legend
  if (!by_since) {
    leg_rect <- legend("bottomleft",
                       legend=c("Sequenced individuals", "USFWS records", "GBIF records"),
                       pch=c(16, 21, 21),
                       col=c(pal[NCOL / 2], "grey20", "grey20"),   ### outline visible on the white box, so sizes read the same as on the map
                       pt.bg=c(NA, usfws_col, gbif_col),
                       pt.lwd=c(1, rec_lwd, rec_lwd),
                       pt.cex=c(1.2, rec_cex, rec_cex),   ### the sizes drawn on the map
                       bty="o", bg="white", cex=1)$rect
  } else {
    leg_rect <- draw_since_legend()
  }
  
  ### Scale bar, bottom right: 50 km with end ticks, or on the years-since figure
  ### a single 10 km line; moved above the legend if the two would overlap.
  ### Left off the "_no_scalebar" copies
  if (!show_sbar) return(invisible(NULL))
  sb_m <- if (by_since) 10000 else 50000
  usr <- par("usr")
  x <- usr[2] - 0.04 * diff(usr[1:2]) - sb_m
  y <- usr[3] + 0.04 * diff(usr[3:4])
  if (x < leg_rect$left + leg_rect$w + 0.02 * diff(usr[1:2]))
    y <- leg_rect$top + 0.04 * diff(usr[3:4])
  
  if (!by_since) {
    terra::sbar(sb_m, xy=c(x, y), type="line", labels=paste(sb_m / 1000, "km"), ticks=TRUE, cex=0.8)
  } else {
    ### a single line with no end ticks, drawn directly rather than with terra::sbar,
    ### whose halos are fixed in size: a white line under the black one, and the
    ### label with an even white halo (as on the extent indicator)
    lines(c(x, x + sb_m), c(y, y), lwd=sb10_lwd + sb10_halo, col="white", xpd=TRUE)
    lines(c(x, x + sb_m), c(y, y), lwd=sb10_lwd, col="black", xpd=TRUE)
    lab <- paste(sb_m / 1000, "km")
    xo  <- sb10_text_halo * strwidth("A")
    yo  <- sb10_text_halo * strheight("A")
    for (th in seq(0, 2 * pi, length.out=73)[-73])
      text(x + sb_m / 2 + cos(th) * xo, y + sin(th) * yo, lab, col="white",
           cex=sb10_cex, adj=c(0.5, sb10_adj_y), xpd=TRUE)
    text(x + sb_m / 2, y, lab, col="black", cex=sb10_cex, adj=c(0.5, sb10_adj_y), xpd=TRUE)
  }
}


################################################################################
### FIGURE 1: SATELLITE
################################################################################

draw_map <- function(by_since = FALSE) {
  
  par(mar=c(0,0,0,0), xaxs="i", yaxs="i")
  
  terra::plotRGB(sat_plot, r=1, g=2, b=3, axes=FALSE, scale=255)
  plot(states_proj, add=TRUE, lwd=0.5)
  
  draw_overlay(by_since)
}

save_both(file.path(map_dir, "quino_map_satellite"),
          width=fig_height / fact, height=fig_height, draw_map)

### Second version: USFWS records coloured by years since last recorded
save_both(file.path(map_dir, "quino_map_satellite_years_since"),
          width=fig_height / fact, height=fig_height, function() draw_map(by_since=TRUE))


################################################################################
### FIGURE 2: SUITABILITY
### Suitability over the satellite image, so cells outside the suitability surface
### (ocean, beyond his extent) show the imagery rather than blank page
################################################################################

draw_suit <- function() {
  
  par(mar=c(0,0,0,0), xaxs="i", yaxs="i")
  
  terra::plotRGB(sat_plot, r=1, g=2, b=3, axes=FALSE, scale=255)
  plot(suit_proj, add=TRUE, axes=FALSE, legend=FALSE, col=suit_cols,
       range=suit_rng)
  plot(states_proj, add=TRUE, lwd=0.5)
  
  draw_overlay()
  
  ### Suitability colour bar, top right
  usr <- par("usr")
  box_x <- usr[1] + c(0.66, 0.98) * diff(usr[1:2])
  bx    <- usr[1] + c(0.84, 0.89) * diff(usr[1:2])
  by    <- usr[3] + c(0.72, 0.90) * diff(usr[3:4])
  ys    <- seq(by[1], by[2], length.out=length(suit_cols) + 1)
  rect(box_x[1], by[1] - 0.03 * diff(usr[3:4]),
       box_x[2], by[2] + 0.07 * diff(usr[3:4]),
       col="white", border="black")
  rect(bx[1], ys[-length(ys)], bx[2], ys[-1], col=suit_cols, border=NA)
  rect(bx[1], by[1], bx[2], by[2], border="black")
  text(bx[1], by, sprintf("%.2f", suit_rng), pos=2, cex=1)
  text(mean(box_x), by[2] + 0.035 * diff(usr[3:4]), "Suitability", cex=1)
}

save_both(file.path(map_dir, "quino_map_suitability"),
          width=fig_height / fact, height=fig_height, draw_suit)

cat(sprintf("Wrote quino_map_satellite, quino_map_satellite_years_since and quino_map_suitability to %s, %.2f x %.2f in\n",
            map_dir, fig_height / fact, fig_height))


################################################################################
### EXTENT INDICATOR, AS IN THE HETAERINA MAP
### Satellite background and state boundaries over California + 200 km, extended
### 20% farther south, with the Quino map extent outlined. Imagery as in the Hetaerina satellite map:
### zoom 7, extended 15% north, cached
################################################################################

### The southern edge is moved down by SOUTH_EXTRA of the extent's height, so the
### figure is taller; the imagery is cached under a name carrying that, since the
### earlier cached image does not reach this far south
SOUTH_EXTRA <- 0.20   ### fraction of the extent's height added to the south

study_extent          <- vect(CA_SHP)
study_extent_map_proj <- project(study_extent, custom_projection)
ind_extent_proj       <- ext(buffer(convHull(study_extent_map_proj), 200000))
ind_extent_proj[3]    <- ind_extent_proj[3] - SOUTH_EXTRA * (ind_extent_proj[4] - ind_extent_proj[3])

ind_sat_cache <- file.path(map_dir, sprintf("satellite_indicator_zoom7_south%d_3310.tif",
                                            round(100 * SOUTH_EXTRA)))

if (file.exists(ind_sat_cache)) {
  
  cat("Loading cached indicator satellite background\n")
  ind_sat_proj <- rast(ind_sat_cache)
  
} else {
  
  if (!requireNamespace("maptiles", quietly=TRUE)) install.packages("maptiles")
  library(maptiles)
  
  ind_extent_ll <- project(as.polygons(ind_extent_proj, crs=custom_projection), "EPSG:4326")
  
  ### Extend source imagery 15% farther north
  ind_sat_ext_ll    <- ext(ind_extent_ll)
  ind_lat_span      <- ind_sat_ext_ll[4] - ind_sat_ext_ll[3]
  ind_sat_ext_ll[4] <- ind_sat_ext_ll[4] + 0.15 * ind_lat_span
  
  ind_sat_raw <- maptiles::get_tiles(as.polygons(ind_sat_ext_ll, crs="EPSG:4326"),
                                     provider="Esri.WorldImagery", crop=TRUE, zoom=7)
  
  ind_sat_proj <- project(ind_sat_raw, custom_projection, method="bilinear")
  ind_sat_proj <- crop(ind_sat_proj, ind_extent_proj)
  
  writeRaster(ind_sat_proj, ind_sat_cache, overwrite=TRUE)
}

ind_states_proj <- crop(project(states_provinces, custom_projection), ind_extent_proj)
quino_box_proj  <- as.polygons(map_extent_proj, crs=custom_projection)

ind_sat_plot <- clamp(ind_sat_proj * SAT_BRIGHTEN, lower=0, upper=255, values=TRUE)

### Scale bar: a single 500 km line with no end ticks, bottom left
sbar_m     <- 500000   ### scale bar length, metres
sbar_cex   <- 4.416    ### scale bar text
sbar_lwd   <- 15       ### scale bar line width
sbar_halo  <- 6.3      ### white halo: line drawn this much wider in white underneath (sbar's own is 1)
sbar_text_halo <- 0.42 ### white halo around the label, as a fraction of the size of a letter (sbar's own is 0.1)
sbar_adj_y <- -0.7     ### label gap above the line, in label heights (more negative is farther)

### Figure aspect ratio
ind_fact <- (ext(ind_sat_proj)[4] - ext(ind_sat_proj)[3]) / (ext(ind_sat_proj)[2] - ext(ind_sat_proj)[1])

draw_indicator <- function() {
  par(mar=c(0,0,0,0), xaxs="i", yaxs="i")
  terra::plotRGB(ind_sat_plot, r=1, g=2, b=3, axes=FALSE, scale=255)
  plot(ind_states_proj, add=TRUE, lwd=3)
  plot(quino_box_proj, add=TRUE, border="red", lwd=13.5)
  if (!show_sbar) return(invisible(NULL))   ### no scale bar on the "_no_scalebar" copy
  usr <- par("usr")
  ### drawn directly rather than with terra::sbar, whose halos are fixed in size:
  ### a white line under the black one, and the label with a white halo
  x0 <- usr[1] + 0.04 * diff(usr[1:2])
  y0 <- usr[3] + 0.04 * diff(usr[3:4])
  lines(c(x0, x0 + sbar_m), c(y0, y0), lwd=sbar_lwd + sbar_halo, col="white", xpd=TRUE)
  lines(c(x0, x0 + sbar_m), c(y0, y0), lwd=sbar_lwd, col="black", xpd=TRUE)
  ### label halo: white copies of the label shifted around a full circle, then the
  ### black label on top. terra::halo leaves out the first eighth of the circle
  ### (up and to the right), so its halo is thin there; this one is even all round,
  ### at the same radius terra::halo used
  lab <- paste(sbar_m / 1000, "km")
  xo  <- sbar_text_halo * strwidth("A")
  yo  <- sbar_text_halo * strheight("A")
  for (th in seq(0, 2 * pi, length.out=73)[-73])
    text(x0 + sbar_m / 2 + cos(th) * xo, y0 + sin(th) * yo, lab, col="white",
         cex=sbar_cex, adj=c(0.5, sbar_adj_y), xpd=TRUE)
  text(x0 + sbar_m / 2, y0, lab, col="black", cex=sbar_cex, adj=c(0.5, sbar_adj_y), xpd=TRUE)
}

save_both(file.path(map_dir, "quino_map_extent_indicator"),
          width=7, height=7 * ind_fact, draw_indicator)

cat("Wrote quino_map_extent_indicator to", map_dir, "\n")