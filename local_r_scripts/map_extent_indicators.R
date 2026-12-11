################################################################################
### EUPHYDRYAS EDITHA QUINO EXTENT INDICATORS FOR THE TWO BOUNDING BOXES
### One extent indicator per rectangle (bbox_3310 and bbox_3310_smaller), drawn
### exactly as the extent indicator in sampling_map_figure.R: the same
### zoomed-out extent (California + 200 km), the same cached zoom-7 satellite
### background, state lines at lwd 3, and the box in red at lwd 13.5
################################################################################

library(terra)

### The folder holding the analysis tree that the paths below are relative to.
### Set QUINO_DATA to that folder, or run with it as the working directory.
DATA <- Sys.getenv("QUINO_DATA", ".")
setwd(DATA)

BBOX_DIR    <- "Euphydryas/quino/sdm_extents"   ### bbox_3310.shp and bbox_3310_smaller.shp, from the species distribution modelling
BBOXES      <- c("bbox_3310", "bbox_3310_smaller")
SPATIAL_DIR <- Sys.getenv("QUINO_SPATIAL", file.path(DATA, "spatial"))   ### state and country outlines, and the cached satellite imagery
CA_SHP      <- file.path(SPATIAL_DIR, "ca_state_boundary/CA_State_TIGER2016.shp")
STATES      <- file.path(SPATIAL_DIR, "Natural_Earth_data/ne_10m_admin_1_states_provinces/ne_10m_admin_1_states_provinces.shp")
map_dir     <- "Euphydryas/quino/figures/map"
dir.create(map_dir, recursive=TRUE, showWarnings=FALSE)

### Figure projection, as in the map script
custom_projection <- "EPSG:3310"   ### NAD83 / California Albers, as in the map script

### Every figure is written twice, as a PDF and a JPEG, drawn by the same code
save_fig <- function(path_no_ext, width, height, draw) {
  pdf(paste0(path_no_ext, ".pdf"), width = width, height = height)
  draw(); dev.off()
  jpeg(paste0(path_no_ext, ".jpg"), width = width, height = height,
       units = "in", res = 300, quality = 95)
  draw(); dev.off()
  invisible(path_no_ext)
}

### Every indicator is written with and without its scale bar; the second copy
### carries "_no_scalebar" in its name. The draw function checks show_sbar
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
### ZOOMED-OUT EXTENT AND SATELLITE BACKGROUND, AS IN THE MAP SCRIPT, EXTENDED SOUTH
### The extent of the map script's indicator (California + 200 km), with its
### southern edge moved down by SOUTH_EXTRA of its height, so the figure is taller.
### The imagery is downloaded as in the map script but cached under its own
### name, since the map script's cached image does not reach this far south
################################################################################

SOUTH_EXTRA <- 0.20   ### fraction of the extent's height added to the south
SAT_BRIGHTEN <- 1.15  ### satellite imagery brightened by 15%, capped at full brightness
sbar_m       <- 500000   ### scale bar length, metres
sbar_cex     <- 4.416    ### scale bar text
sbar_lwd     <- 15       ### scale bar line width
sbar_halo    <- 6.3      ### white halo: line drawn this much wider in white underneath (sbar's own is 1)
sbar_text_halo <- 0.42   ### white halo around the label, as a fraction of the size of a letter (sbar's own is 0.1)
sbar_adj_y   <- -0.7     ### label gap above the line, in label heights (more negative is farther)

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

states_provinces <- vect(STATES)
ind_states_proj  <- crop(project(states_provinces, custom_projection), ind_extent_proj)

### Brightened copy for plotting; the cached imagery itself is left unchanged
ind_sat_plot <- clamp(ind_sat_proj * SAT_BRIGHTEN, lower=0, upper=255, values=TRUE)

### Figure aspect ratio
ind_fact <- (ext(ind_sat_proj)[4] - ext(ind_sat_proj)[3]) / (ext(ind_sat_proj)[2] - ext(ind_sat_proj)[1])


################################################################################
### ONE EXTENT INDICATOR PER BOX
### Each box is a rectangle in California Albers (EPSG:3310), the projection of
### the map, so it is drawn as is with no reprojection. Its .prj file uses ESRI's
### name for EPSG:3310, so the CRS is set to match the map's exactly
################################################################################


for (b in BBOXES) {
  
  box_proj <- vect(file.path(BBOX_DIR, paste0(b, ".shp")))
  crs(box_proj) <- custom_projection
  
  ### report if any part of the box falls outside the zoomed-out extent
  be <- ext(box_proj)
  outside <- be[1] < ind_extent_proj[1] || be[2] > ind_extent_proj[2] ||
    be[3] < ind_extent_proj[3] || be[4] > ind_extent_proj[4]
  cat(b, if (outside) ": part of the box lies outside the indicator extent and is cut at its edge\n"
      else ": box lies within the indicator extent\n")
  
  draw_indicator <- function() {
    par(mar=c(0,0,0,0), xaxs="i", yaxs="i")
    terra::plotRGB(ind_sat_plot, r=1, g=2, b=3, axes=FALSE, scale=255)
    plot(ind_states_proj, add=TRUE, lwd=3)
    plot(box_proj, add=TRUE, border="red", lwd=13.5)
    if (!show_sbar) return(invisible(NULL))   ### no scale bar on the "_no_scalebar" copy
    
    ### Scale bar, bottom left: a single line with no end ticks, as on the years-since map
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
  
  save_both(file.path(map_dir, paste0("quino_map_extent_indicator_", b)),
            width=7, height=7 * ind_fact, draw_indicator)
  
  cat("Wrote", paste0("quino_map_extent_indicator_", b), "to", map_dir, "\n")
}