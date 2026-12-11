### List of required packages
required.pkg <- c("writexl")
pkgs.not.installed <- required.pkg[!sapply(required.pkg, function(p) require(p, character.only=T))]
if (length(pkgs.not.installed) > 0) install.packages(pkgs.not.installed, dependencies=TRUE)
lapply(required.pkg, library, character.only = TRUE)

### Set wd
### The folder holding the analysis tree that the paths below are relative to.
### Set QUINO_DATA to that folder, or run with it as the working directory.
DATA <- Sys.getenv("QUINO_DATA", ".")
setwd(DATA)

### Supplementary table of all sequenced Quino specimens, written to Excel.
### One row per specimen, from the full metadata sheet, so the specimens
### excluded before analysis are included.

### Paths
META_CSV <- "Euphydryas/Euphydryas_metadata_vcf_order.csv"
ELEV_TSV <- Sys.getenv("QUINO_ELEV", "Euphydryas/quino/data/quino_elevations.tsv")   ### location_ID and elevation in m; the same values as
   ### inputs/locality_elevations.tsv in this repository
OUT_XLSX <- "Euphydryas/quino/results/quino_specimen_metadata.xlsx"

N_EXPECTED       <- 63     ### Quino specimens sequenced
COUNTY_SPLIT_LAT <- 33.0   ### above is Riverside County, below San Diego County

for (f in c(META_CSV, ELEV_TSV)) if (!file.exists(f)) stop("missing input: ", f)


################### Load ######################################################

meta <- read.csv(META_CSV, stringsAsFactors = FALSE)
q_all <- meta[grepl("^Q", meta$location_ID), ]

### Dropped from everything on this species
DROP <- c("Eupedi_quino_ind_063")
q <- q_all[!q_all$sample %in% DROP, ]
cat("Quino specimens sequenced:", nrow(q), "\n")
if (nrow(q) != N_EXPECTED) stop("expected ", N_EXPECTED, " specimens, found ", nrow(q),
                                "; table not written")

el <- read.table(ELEV_TSV, sep = "\t", col.names = c("location_ID", "elev"),
                 stringsAsFactors = FALSE)


################### Table #####################################################

tab <- data.frame(
  sample_ID     = sub("^Eupedi_", "", q$sample),
  location_ID   = q$location_ID,
  county        = ifelse(q$lat >= COUNTY_SPLIT_LAT, "Riverside", "San Diego"),
  latitude      = q$lat,
  longitude     = q$lon,
  date_collected = sprintf("%04d-%02d-%02d", as.integer(q$year),
                           as.integer(q$month), as.integer(q$day)),
  elevation_m   = round(el$elev[match(q$location_ID, el$location_ID)], 1),
  stringsAsFactors = FALSE
)

### San Diego first, then by locality and specimen
tab <- tab[order(tab$county != "San Diego", tab$location_ID, tab$sample_ID), ]

### anything that did not fill
for (v in names(tab)) {
  miss <- is.na(tab[[v]]) | tab[[v]] == "" | grepl("NA", tab[[v]])
  if (any(miss)) cat(sprintf("%-15s missing for %d specimens: %s\n", v, sum(miss),
                             paste(unique(tab$location_ID[miss]), collapse = " ")))
}

write_xlsx(tab, OUT_XLSX)
cat("\nWrote", nrow(tab), "specimens to", OUT_XLSX, "\n")