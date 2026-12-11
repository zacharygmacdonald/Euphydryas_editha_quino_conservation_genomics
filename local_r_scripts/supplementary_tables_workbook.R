### List of required packages
required.pkg <- c("openxlsx", "readxl")
pkgs.not.installed <- required.pkg[!sapply(required.pkg, function(p) require(p, character.only=T))]
if (length(pkgs.not.installed) > 0) install.packages(pkgs.not.installed, dependencies=TRUE)
lapply(required.pkg, library, character.only = TRUE)

### Set wd
### The folder holding the analysis tree that the paths below are relative to.
### Set QUINO_DATA to that folder, or run with it as the working directory.
DATA <- Sys.getenv("QUINO_DATA", ".")
setwd(DATA)

################################################################################
### ALL SUPPLEMENTARY TABLES IN ONE EXCEL FILE
###
### Reads the finished outputs of the analysis scripts and writes every
### supplementary table to supplemental_tables.xlsx, one sheet per table.
### Tables are numbered S1, S2, ... in the order they are listed in TABLES
### below, which follows the order of the Supplementary Materials; to renumber,
### reorder that list.
###
### A table whose input files are not there yet is written as a placeholder
### sheet that names the missing files, so the numbering stays fixed and the
### script runs to the end. A table whose files are there but fail a check is
### written as an ERROR sheet with the reason. Both are listed at the end of
### the run. Rerun once the files arrive.
###
### Nothing is refitted or recalculated here, except F_ROH from runs of 100 kb
### or more, computed exactly as in the ROH plotting script; values are taken
### from the files as they are, and only renamed, reshaped, and rounded for
### reading. Every sheet is in 10-point type with a border above and below the
### header row and below the last row, as in the MLPE tables.
################################################################################

### Paths
RES_DIR   <- "Euphydryas/quino/results"
PAPER     <- "Euphydryas/quino/data/paper_data"
KEN_DIR   <- "Euphydryas/quino/sdm_tables"   ### performance and habitat tables, from the species distribution modelling

SPEC_XLSX <- file.path(RES_DIR, "quino_specimen_metadata.xlsx")           ### specimen_table.R
IND_CSV   <- file.path(PAPER,   "metadata_individuals.csv")               ### cluster, per-individual statistics
RUNS_CSV  <- file.path(PAPER,   "roh_runs.csv")                           ### cluster, every ROH
PERF_CSV  <- file.path(KEN_DIR, "TableS_performance.csv")                 ### species distribution modelling
LOSS_CSV  <- file.path(KEN_DIR, "TableS_habitat_loss.csv")                ### species distribution modelling
REFU_CSV  <- file.path(KEN_DIR, "TableS_efugia_agreement_summary.csv")    ### species distribution modelling
MLPE_XLSX <- file.path(RES_DIR, "quino_MLPE_tables.xlsx")                 ### written by mlpe_landscape_models.R
TRENV_CSV <- file.path(PAPER,   "translocation_environment.csv")          ### cluster, release-record coordinates
TROFF_CSV <- file.path(PAPER,   "translocation_offset.csv")               ### cluster
CLOFF_CSV <- file.path(RES_DIR, "quino_genomic_offset_localities.csv")    ### cluster, 33_supp_offset_table.R
AMLOC_CSV <- file.path(RES_DIR, "quino_assisted_migration_localities.csv")   ### cluster, donor matching
AMCOM_CSV <- file.path(RES_DIR, "quino_assisted_migration_combinations.csv") ### cluster, donor matching
OUT_XLSX  <- file.path(RES_DIR, "supplemental_tables.xlsx")

AUTOSOME_BP <- 576167126   ### autosomal span, the F_ROH denominator in the ROH script

### numbers stored as text with thousands separators, e.g. "6,815"
as_num <- function(x) as.numeric(gsub(",", "", x))

### scenario columns in the cluster files are written SSP245, SSP370, SSP585
SCEN <- c(SSP245 = "SSP2-4.5", SSP370 = "SSP3-7.0", SSP585 = "SSP5-8.5")

### columns that must be present in a file before it is used
need_cols <- function(d, cols, f) {
  miss <- setdiff(cols, names(d))
  if (length(miss) > 0) stop(basename(f), " lacks columns: ", paste(miss, collapse = ", "))
}

### San Diego first, then by locality, as in Table S1
county_lab <- function(x) ifelse(x %in% c("SanDiego", "San Diego"), "San Diego", x)
by_county  <- function(d) d[order(d$County != "San Diego", d$Locality), ]

### locality codes renumbered without gaps (Q26 becomes Q25), in the order of
### the codes in the specimen table; used for every table that names localities
loc_code <- function(x) {
  old <- sort(unique(as.character(read_excel(SPEC_XLSX)$location_ID)))
  new <- setNames(sprintf("Q%02d", seq_along(old)), old)
  y <- unname(new[x])
  if (anyNA(y)) stop("locality codes not in the specimen table: ", paste(unique(x[is.na(y)]), collapse = ", "))
  y
}


################### Table builders #############################################
### Each returns one data frame. Column names are the table headers.

build_specimens <- function() {
  d <- as.data.frame(read_excel(SPEC_XLSX))
  hdr <- c(sample_ID = "Specimen", location_ID = "Locality", county = "County",
           latitude = "Latitude", longitude = "Longitude",
           date_collected = "Date collected", elevation_m = "Elevation (m)")
  need_cols(d, names(hdr), SPEC_XLSX)
  d <- d[, names(hdr)]; names(d) <- hdr
  d$Locality <- loc_code(d$Locality)
  if (nrow(d) != 63) stop("expected 63 specimens, found ", nrow(d))
  
  ### per-individual statistics for the 59 analysed individuals; the four
  ### excluded specimens are left blank
  ind <- read.csv(IND_CSV, stringsAsFactors = FALSE)
  run <- read.csv(RUNS_CSV, stringsAsFactors = FALSE)
  need_cols(ind, c("sample", "mean_depth", "callable_fraction", "het"), IND_CSV)
  need_cols(run, c("sample", "length_bp"), RUNS_CSV)
  if (nrow(ind) != 59) stop("expected 59 analysed individuals in ", basename(IND_CSV), ", found ", nrow(ind))
  froh100 <- sapply(ind$sample, function(s)
    sum(run$length_bp[run$sample == s & run$length_bp >= 1e5]) / AUTOSOME_BP)
  cat("  mean F_ROH, runs of 100 kb or more:", signif(mean(froh100), 3), "(Results: 0.000158)\n")
  cat("  mean heterozygosity:", signif(mean(ind$het), 3), "(Results: 0.0192)\n")
  i <- match(d$Specimen, sub("^Eupedi_", "", ind$sample))
  if (sum(!is.na(i)) != 59) stop("only ", sum(!is.na(i)), " of 59 analysed individuals matched the specimens")
  d[["Mean depth (x)"]]                 <- round(ind$mean_depth[i], 1)
  d[["Callable autosomes (%)"]]         <- round(100 * ind$callable_fraction[i], 1)
  d[["Heterozygosity"]]                 <- round(ind$het[i], 4)
  d[["F_ROH (runs ≥ 100 kb)"]]     <- signif(froh100[i], 3)
  ### why the four excluded specimens have no statistics: quino_ind_046 exceeded
  ### 25% missing genotypes (Euphydryas_metadata_script.R); the other three were
  ### the lower-coverage members of pairs with kinship above 0.10
  ### (Euphydryas_e_quino_PCA.R)
  why <- c(quino_ind_046 = "excluded, > 25% missing genotypes",
           quino_ind_036 = "excluded, related pair (lower coverage)",
           quino_ind_052 = "excluded, related pair (lower coverage)",
           quino_ind_062 = "excluded, related pair (lower coverage)")
  if (!setequal(d$Specimen[is.na(i)], names(why)))
    stop("excluded specimens are not the four expected: ", paste(d$Specimen[is.na(i)], collapse = ", "))
  status <- ifelse(is.na(i), why[d$Specimen], "analysed")
  d <- cbind(d[, 1:7], Status = unname(status), d[, -(1:7)], stringsAsFactors = FALSE)
  d
}

### the model performance table, Quino models only
build_performance <- function(f) {
  p <- read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
  need_cols(p, c("Model", "Presences", "Background", "TSS threshold", "P10 threshold",
                 "TPR", "TNR", "TSS", "AUC", "Boyce"), f)
  data.frame(Model = p$Model, Presences = p$Presences, `Background points` = p$Background,
             `TSS threshold` = as_num(p$`TSS threshold`), `P10 threshold` = as_num(p$`P10 threshold`),
             TPR = p$TPR, TNR = p$TNR, TSS = p$TSS, AUC = p$AUC, Boyce = p$Boyce,
             check.names = FALSE, stringsAsFactors = FALSE)
}

### Table S2 holds the four Quino models only; hostplant models are reported
### in the main text
build_performance_all <- function() build_performance(PERF_CSV)

build_habitat <- function() {
  l <- read.csv(LOSS_CSV, check.names = FALSE, stringsAsFactors = FALSE)
  need_cols(l, c("Model", "Threshold", "Threshold value", "Scenario", "Suitable area (km2)",
                 "Study area (%)", "Change from present (%)"), LOSS_CSV)
  ### year ranges with an en dash, as in the manuscript: "Present (1991\u20132020)"
  scen <- gsub("([0-9]{4})-([0-9]{4})", "\\1\u2013\\2", l$Scenario)
  d <- data.frame(l$Model, l$Threshold, as_num(l$`Threshold value`), scen,
                  as_num(l$`Suitable area (km2)`), as_num(l$`Study area (%)`),
                  as_num(l$`Change from present (%)`), stringsAsFactors = FALSE)
  names(d) <- c("Model", "Threshold", "Threshold value", "Scenario", "Suitable area (km²)",
                "Study area (%)", "Change from present (%)")
  d
}

build_refugia <- function() {
  r <- read.csv(REFU_CSV, stringsAsFactors = FALSE)
  need_cols(r, c("scenarios", "n_models", "area_at_least_km2",
                 "n_patches_at_least", "largest_patch_at_least_km2"), REFU_CSV)
  if (length(unique(r$scenarios)) != 1) stop("the file holds more than one scenario set")
  ### every column counts cells where at least this many models agree, as the
  ### caption states and the Results report; the exact-agreement area is not used
  d <- data.frame(r$n_models, r$area_at_least_km2, r$n_patches_at_least,
                  r$largest_patch_at_least_km2)
  names(d) <- c("Models agreeing", "Area (km²)", "Patches", "Largest patch (km²)")
  d
}

### the MLPE script writes these as its Tables S2 to S5; only the sheet is read.
### Labels such as "IBR (habitat resistance (linear, 4800 m))" lose their
### doubled parentheses, becoming "IBR (habitat resistance, linear, 4800 m)",
### and the county split, which does not apply within Riverside County, reads
### "n/a" there rather than blank. Predictor names are shortened to the
### manuscript's terms: "veg. greenness" becomes "EVI" and "solar heat load"
### becomes "heat load"
fix_label <- function(x) {
  x <- sub("\\(habitat resistance \\((.*)\\)\\)$", "(habitat resistance, \\1)", x)
  x <- gsub("veg. greenness", "EVI", x, fixed = TRUE)
  gsub("solar heat load", "heat load", x, fixed = TRUE)
}
build_mlpe <- function(sheet) function() {
  if (!sheet %in% excel_sheets(MLPE_XLSX))
    stop(basename(MLPE_XLSX), " has no sheet '", sheet, "'; its sheets are: ",
         paste(excel_sheets(MLPE_XLSX), collapse = ", "))
  d <- as.data.frame(read_excel(MLPE_XLSX, sheet = sheet))
  names(d) <- fix_label(names(d))
  ### beta arrives at four significant figures (0.0015080 beside 0.0002807),
  ### which Excel would show with differing precision; six decimals is three
  ### significant figures or more for every value and one fixed width
  if ("\u03b2" %in% names(d)) d[["\u03b2"]] <- round(d[["\u03b2"]], 6)
  for (j in which(sapply(d, is.character))) d[[j]] <- fix_label(d[[j]])
  if (all(c("Analysis", "County split") %in% names(d)))
    d$`County split`[is.na(d$`County split`) & grepl("Riverside", d$Analysis)] <- "n/a"
  ### the importance table: say why a cell is empty. Within Riverside, a
  ### predictor in no model was excluded by the collinearity rule (its
  ### correlation with distance exceeds 0.7, since even alone it was not fitted),
  ### and the county split does not apply; the drop-one column is empty for
  ### predictors not in the best model. The labels are written as text over the
  ### empty cells, so the numbers stay numbers
  riv <- grep("Riverside", names(d)); drp <- grep("when dropped", names(d))
  if (names(d)[1] == "Predictor" && length(riv) == 1 && length(drp) == 1) {
    note <- function(r, j, txt) data.frame(row = r, col = j, text = txt, stringsAsFactors = FALSE)
    nr <- which(is.na(d[[riv]])); nd <- which(is.na(d[[drp]]))
    attr(d, "notes") <- rbind(
      note(nr, rep(riv, length(nr)),
           ifelse(d$Predictor[nr] == "county split", "n/a", "excluded (|r| > 0.7 with distance)")),
      note(nd, rep(drp, length(nd)), rep("not in best model", length(nd))))
  }
  ### the correlation matrix arrives sorted as text, so 1200 m comes before
  ### 300 m; put it in model order: IBD, IBR linear then exponential from
  ### unsmoothed to 4800 m, then IBE in its original order
  if (names(d)[1] == "Predictor" && setequal(d$Predictor, names(d)[-1])) {
    grp <- ifelse(d$Predictor == "IBD (straight line)", 1,
                  ifelse(d$Predictor == "IBD (log-like)", 2,
                         ifelse(grepl("^IBR .*linear", d$Predictor), 3,
                                ifelse(grepl("^IBR .*exponential", d$Predictor), 4, 5))))
    rad <- suppressWarnings(as.numeric(sub(".*, ([0-9]+) m\\)$", "\\1", d$Predictor)))
    rad[is.na(rad)] <- 0
    o <- order(grp, ifelse(grp == 5, seq_along(grp), rad))
    d <- d[o, c(1, o + 1)]
  }
  d
}

build_translocations <- function() {
  tr  <- read.csv(TROFF_CSV, stringsAsFactors = FALSE)
  env <- read.csv(TRENV_CSV, stringsAsFactors = FALSE)
  need_cols(tr, c("pair", "source_site", "recipient", "model", "offset",
                  "percentile_in_locality_pairs", "reference_pairs", "env_distance_standardised"), TROFF_CSV)
  need_cols(env, c("site", "lat", "lon"), TRENV_CSV)
  tr  <- tr[!is.na(tr$reference_pairs), ]          ### the translocations, not the future-climate rows
  cnd <- tr[tr$model == "conditioned_PC1_3", ]
  unc <- tr[tr$model == "unconditioned", ]
  if (nrow(cnd) != 8 || nrow(unc) != 8 || !setequal(cnd$pair, unc$pair))
    stop("expected the same 8 translocations under both models")
  unc <- unc[match(cnd$pair, unc$pair), ]
  ### great-circle distance between the release-record coordinates of source
  ### (the permit coordinate) and recipient
  src <- match(paste0(cnd$source_site, "_permit"), env$site)
  rec <- match(cnd$recipient, env$site)
  if (anyNA(src) || anyNA(rec)) stop("sites missing from ", basename(TRENV_CSV), ": ",
                                     paste(unique(c(paste0(cnd$source_site, "_permit")[is.na(src)], cnd$recipient[is.na(rec)])), collapse = ", "))
  rad <- pi / 180
  a   <- sin((env$lat[rec] - env$lat[src]) * rad / 2)^2 +
    cos(env$lat[src] * rad) * cos(env$lat[rec] * rad) * sin((env$lon[rec] - env$lon[src]) * rad / 2)^2
  km  <- 2 * 6371.0088 * asin(sqrt(a))
  ### the files spell the source McMillan; the manuscript's spelling is McMillian
  d <- data.frame(Source = sub("^McMillan$", "McMillian", cnd$source_site), Recipient = cnd$recipient,
                  `Geographic distance (km)` = round(km, 1),
                  `Environmental distance` = round(cnd$env_distance_standardised, 2),
                  `Offset, conditioned RDA` = round(cnd$offset, 3),
                  `Pairs with smaller offset, conditioned RDA (%)` = round(cnd$percentile_in_locality_pairs, 1),
                  `Offset, unconditioned RDA` = round(unc$offset, 3),
                  `Pairs with smaller offset, unconditioned RDA (%)` = round(unc$percentile_in_locality_pairs, 1),
                  check.names = FALSE, stringsAsFactors = FALSE)
  d[order(d$Source, -d$`Offset, conditioned RDA`), ]
}

### one row per sampled locality: offsets under each scenario for both models,
### then a third set of per-scenario columns (climate change magnitude, or
### climate distance to the recipient patch)
build_locality_offsets <- function(f, third_prefix, third_label) function() {
  x <- read.csv(f, stringsAsFactors = FALSE)
  cols <- c(outer(c("cond_", "uncond_", third_prefix), names(SCEN), paste0))
  need_cols(x, c("locality", "county", "elevation_m", cols), f)
  if (nrow(x) != 25) stop("expected 25 localities, found ", nrow(x))
  d <- data.frame(Locality = loc_code(x$locality), County = county_lab(x$county),
                  `Elevation (m)` = round(x$elevation_m, 1),
                  check.names = FALSE, stringsAsFactors = FALSE)
  ### four decimals, as the cluster wrote them: at three, ties change the
  ### Spearman correlations reported in the Results
  for (s in names(SCEN)) d[[paste0("Offset, conditioned RDA, ", SCEN[s])]]   <- round(x[[paste0("cond_", s)]], 4)
  for (s in names(SCEN)) d[[paste0("Offset, unconditioned RDA, ", SCEN[s])]] <- round(x[[paste0("uncond_", s)]], 4)
  for (s in names(SCEN)) d[[paste0(third_label, ", ", SCEN[s])]]             <- round(x[[paste0(third_prefix, s)]], 4)
  if (anyNA(d)) stop("missing values")
  by_county(d)
}

build_combinations <- function() {
  x <- read.csv(AMCOM_CSV, stringsAsFactors = FALSE)
  need_cols(x, c("scenario", "model", "combination_size", "localities", "offset",
                 "percent_reduction_vs_best_single"), AMCOM_CSV)
  scen  <- SCEN[toupper(gsub("[^0-9A-Za-z]", "", x$scenario))]
  if (anyNA(scen)) stop("unrecognised scenarios: ", paste(unique(x$scenario[is.na(scen)]), collapse = ", "))
  model <- ifelse(grepl("^uncond", x$model, ignore.case = TRUE), "Unconditioned RDA",
                  ifelse(grepl("^cond", x$model, ignore.case = TRUE), "Conditioned RDA", NA))
  if (anyNA(model)) stop("unrecognised models: ", paste(unique(x$model[is.na(model)]), collapse = ", "))
  d <- data.frame(Scenario = unname(scen), Model = model,
                  `Number of localities` = x$combination_size,
                  Localities = sapply(strsplit(x$localities, "+", fixed = TRUE),
                                      function(v) paste(loc_code(trimws(v)), collapse = "+")),
                  Offset = round(x$offset, 4),
                  `Reduction from best single locality (%)` = round(x$percent_reduction_vs_best_single, 1),
                  check.names = FALSE, stringsAsFactors = FALSE)
  ### permutation null (999 repeats with environment shuffled among localities),
  ### from 35_donor_null.R on the cluster; blank for single localities. Added
  ### only when the columns are in the file. The file's founder_offset column is
  ### not used
  nul <- c(null_mean = "Null mean reduction (%)", null_lo = "Null 2.5% (%)",
           null_hi = "Null 97.5% (%)", p_value = "p")
  if (all(names(nul) %in% names(x))) {
    d[[nul["null_mean"]]] <- round(x$null_mean, 1)
    d[[nul["null_lo"]]]   <- round(x$null_lo, 1)
    d[[nul["null_hi"]]]   <- round(x$null_hi, 1)
    d[[nul["p_value"]]]   <- round(x$p_value, 3)
  } else cat("  Table S12: null columns not in the file yet; written without them\n")
  d[order(d$Model, match(d$Scenario, SCEN), d$`Number of localities`), ]
}


################### Tables, in Supplementary Materials order ###################

TABLES <- list(
  list(what = "Sequenced specimens",                    files = c(SPEC_XLSX, IND_CSV, RUNS_CSV), build = build_specimens),
  list(what = "SDM performance",                        files = PERF_CSV, build = build_performance_all),
  list(what = "Suitable habitat, present and future",   files = LOSS_CSV, build = build_habitat),
  list(what = "Refugia by model agreement",             files = REFU_CSV, build = build_refugia),
  list(what = "MLPE single-predictor models",           files = MLPE_XLSX, build = build_mlpe("Table S2")),
  list(what = "MLPE predictor correlations",            files = MLPE_XLSX, build = build_mlpe("Table S3")),
  list(what = "MLPE ten best combinations",             files = MLPE_XLSX, build = build_mlpe("Table S4")),
  list(what = "MLPE predictor importance",              files = MLPE_XLSX, build = build_mlpe("Table S5")),
  ### climate offsets before translocations: the Methods and Results describe them first
  list(what = "Offsets of sampled localities, future climates", files = CLOFF_CSV,
       build = build_locality_offsets(CLOFF_CSV, "climchange_", "Climate change magnitude")),
  list(what = "Offsets of past translocations",         files = c(TROFF_CSV, TRENV_CSV), build = build_translocations),
  list(what = "Assisted migration, single localities",  files = AMLOC_CSV,
       build = build_locality_offsets(AMLOC_CSV, "climdist_", "Climate distance")),
  list(what = "Assisted migration, combinations",       files = AMCOM_CSV, build = build_combinations)
)


################### Build, with placeholders ###################################

sheets <- list(); status <- character(0)
for (k in seq_along(TABLES)) {
  t  <- TABLES[[k]]
  nm <- paste0("Table S", k)
  cat(nm, "-", t$what, "\n")
  miss <- t$files[!file.exists(t$files)]
  if (length(miss) > 0) {
    sheets[[nm]] <- data.frame(Placeholder = c(paste0(t$what, ": not yet available. Missing:"), miss))
    status[nm]   <- paste("PLACEHOLDER, missing", paste(basename(miss), collapse = ", "))
  } else {
    d <- tryCatch(t$build(), error = function(e) e)
    if (inherits(d, "error")) {
      sheets[[nm]] <- data.frame(Error = paste0(t$what, ": ", conditionMessage(d)))
      status[nm]   <- paste("ERROR,", conditionMessage(d))
    } else {
      sheets[[nm]] <- d
      status[nm]   <- sprintf("written, %d rows, %d columns", nrow(d), ncol(d))
    }
  }
}


################### Write ######################################################

### Excel drops trailing zeros, so each numeric column is given a fixed number
### of decimals, the most any of its values carries (0.22 shows as 0.220 beside
### 0.384), with thousands separators
n_dec <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return(0)
  max(nchar(sub("^[^.]*\\.?", "", sub("0+$", "", sprintf("%.6f", abs(x))))))
}

wb <- createWorkbook()
modifyBaseFont(wb, fontSize = 10)
st_head <- createStyle(fontSize = 10, border = "TopBottom")
st_last <- createStyle(fontSize = 10, border = "Bottom")
for (nm in names(sheets)) {
  d <- sheets[[nm]]
  addWorksheet(wb, nm)
  writeData(wb, nm, d, headerStyle = st_head, keepNA = FALSE)
  nt <- attr(d, "notes")
  if (!is.null(nt)) for (r in seq_len(nrow(nt)))
    writeData(wb, nm, nt$text[r], startCol = nt$col[r], startRow = nt$row[r] + 1)
  for (j in which(sapply(d, is.numeric))) {
    k <- n_dec(d[[j]])
    addStyle(wb, nm, createStyle(numFmt = if (k == 0) "#,##0" else paste0("#,##0.", strrep("0", k))),
             rows = seq_len(nrow(d)) + 1, cols = j, stack = TRUE)
  }
  ### first column left-justified, every other column centred, header included
  addStyle(wb, nm, createStyle(halign = "left"), rows = seq_len(nrow(d) + 1), cols = 1,
           gridExpand = TRUE, stack = TRUE)
  if (ncol(d) > 1)
    addStyle(wb, nm, createStyle(halign = "center"), rows = seq_len(nrow(d) + 1),
             cols = 2:ncol(d), gridExpand = TRUE, stack = TRUE)
  addStyle(wb, nm, st_last, rows = nrow(d) + 1, cols = seq_len(ncol(d)),
           gridExpand = TRUE, stack = TRUE)
  ### widths from the text as displayed (thousands separators and fixed
  ### decimals included, and any labels written over empty cells), since
  ### "auto" measures the raw numbers and leaves 1,083.0 showing as ###
  shown <- lapply(seq_len(ncol(d)), function(j) {
    x <- d[[j]]
    if (is.numeric(x)) formatC(x[!is.na(x)], format = "f", digits = n_dec(x), big.mark = ",")
    else as.character(x[!is.na(x)])
  })
  if (!is.null(nt)) for (r in seq_len(nrow(nt))) shown[[nt$col[r]]] <- c(shown[[nt$col[r]]], nt$text[r])
  w <- sapply(seq_len(ncol(d)), function(j) max(nchar(c(names(d)[j], shown[[j]])), na.rm = TRUE)) + 2
  setColWidths(wb, nm, cols = seq_len(ncol(d)), widths = w)
}
saveWorkbook(wb, OUT_XLSX, overwrite = TRUE)

cat("\nWrote", OUT_XLSX, "\n")
for (nm in names(status)) cat(sprintf("  %-9s %-48s %s\n", nm, TABLES[[match(nm, names(sheets))]]$what, status[nm]))
n_bad <- sum(grepl("^ERROR", status))
if (n_bad > 0) warning(n_bad, " table(s) failed a check; see the ERROR lines above")