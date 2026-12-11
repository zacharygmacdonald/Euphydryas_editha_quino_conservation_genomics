### Author: Zachary G. MacDonald (zmacdona@ucr.edu)
### Claude (Anthropic) was used to standardize and format this script.

### How much genetic variation each group holds, and how much of it they share,
### drawn as proportional circles.
###
### Each circle's AREA is the number of sites at which that group is variable,
### and the AREA of the overlap is the number of sites variable in both groups. The circles
### are therefore an honest picture rather than a schematic: a group with half
### the variation is drawn at half the area, and two groups sharing nine tenths
### of their variation are drawn almost on top of one another.
###
### The top row is what the hypotheses predict, drawn from made-up numbers:
###
###   identical         the two groups hold the same variation
###   partial overlap   each holds variation the other lacks
###   distinct          the groups share almost nothing
###   subset            one group is variable at a fraction of the other's
###                     sites and at none of its own. This is what colonisation
###                     predicts: the founded population carries only the
###                     variation its founders brought.
###
### The bottom row is the data, for the two comparisons that matter: the two
### counties, and high against low elevation within Riverside.
###
### Counts depend on how many individuals are sampled, since more individuals
### turn up more variation, so the groups are compared at equal sample size,
### averaged over repeated subsamples of the larger group. Every count is made
### over one fixed set of sites, those called in all 59 individuals, so the two
### comparisons share a denominator as well as a scale.
###
### The elevation comparison is drawn in orange for low and blue for high; the
### county comparison, which is not an elevational contrast, is drawn in black.
### Both data panels share one scale, so their circles can be compared with
### each other as well as within a panel.

### The folder holding the analysis tree that the paths below are relative to.
### Set QUINO_DATA to that folder, or run with it as the working directory.
DATA <- Sys.getenv("QUINO_DATA", ".")
setwd(DATA)

SHARE_CSV <- "Euphydryas/quino/data/variant_sharing.csv"
IND_TSV   <- "Euphydryas/quino/data/per_individual.tsv"
### every figure this script writes goes in its own subfolder, so the outputs
### of each script stay together
FIG_DIR   <- "Euphydryas/quino/figures/variant_sharing"
PANEL_DIR <- file.path(FIG_DIR, "panels")

### Nothing in the figure is drawn smaller than CEX_MIN. Sizes are set from it
### rather than typed in one by one, so raising it enlarges every piece of text
### and no label can quietly fall below it.
### Two text sizes only: titles, and everything else.
CEX_BIG   <- 2.20                ### panel titles
CEX_SMALL <- 1.85                ### notes and circle labels
CEX_MIN   <- CEX_SMALL
CEX_NOTE  <- CEX_SMALL
CEX_LAB   <- CEX_SMALL
CEX_TITLE <- CEX_BIG

### each comparison: the label in the file, its two groups as written there,
COMPARISONS <- list(
  list(cmp = "Riverside vs San Diego",
       groups = c("SanDiego", "Riverside"),
       labels = c("San Diego", "Riverside"),
       title  = "San Diego vs. Riverside"),
  list(cmp = "Riverside High vs Riverside Low",
       groups = c("RiversideLow", "RiversideHigh"),
       labels = c("Low elevation", "High elevation"),
       title  = "High vs. low elevation, Riverside"))

for (f in c(SHARE_CSV, IND_TSV)) if (!file.exists(f)) stop("missing input: ", f)
dir.create(FIG_DIR,   showWarnings = FALSE, recursive = TRUE)
dir.create(PANEL_DIR, showWarnings = FALSE, recursive = TRUE)


################################################################################
### GEOMETRY
###
### Two circles of radius r1 and r2 whose centres are d apart overlap in a lens
### whose area has a closed form. There is no closed form for d given the area,
### so d is solved numerically. Where one group's alleles are entirely
### contained in the other's, the lens equals the smaller circle and the
### solution is d = r1 - r2, a circle drawn inside a circle.
################################################################################

lens_area <- function(d, r1, r2) {
  if (d >= r1 + r2) return(0)
  if (d <= abs(r1 - r2)) return(pi * min(r1, r2)^2)
  r1^2 * acos((d^2 + r1^2 - r2^2) / (2 * d * r1)) +
    r2^2 * acos((d^2 + r2^2 - r1^2) / (2 * d * r2)) -
    0.5 * sqrt((-d + r1 + r2) * (d + r1 - r2) * (d - r1 + r2) * (d + r1 + r2))
}

centre_distance <- function(r1, r2, target) {
  target <- min(target, pi * min(r1, r2)^2)
  if (target <= 0) return(r1 + r2)
  if (isTRUE(all.equal(target, pi * min(r1, r2)^2))) return(abs(r1 - r2))
  uniroot(function(d) lens_area(d, r1, r2) - target,
          lower = abs(r1 - r2) + 1e-9, upper = r1 + r2 - 1e-9)$root
}

### one pair of circles, areas proportional to the counts. Labels sit outside
### the circles, to the left and right, so they never overlap the shapes or
### each other however much the circles overlap.
draw_pair <- function(a, b, shared, col_a, col_b, lab_a = "", lab_b = "",
                      title = "", note = "", cex_lab = CEX_LAB,
                      cex_title = CEX_TITLE, cex_note = CEX_NOTE, ref = NULL) {
  ### ref fixes the scale. Without it each panel is scaled to its own largest
  ### circle, so two panels cannot be compared by eye however carefully the
  ### counts are made comparable. The data panels pass the same ref, the
  ### expectation panels do not, since their numbers are illustrative.
  scale <- 1 / sqrt(if (is.null(ref)) max(a, b) else ref)
  r1 <- sqrt(a / pi) * scale
  r2 <- sqrt(b / pi) * scale
  ### areas are scaled by scale^2, so the target overlap area scales with it
  d  <- centre_distance(r1, r2, shared * scale^2)
  
  ### the canvas is only a little wider than the circles, with room below them
  ### for the group labels, so nothing sits in empty space
  ### Panels with labels under the circles need room for them; the expectation
  ### panels have none, so they are drawn short rather than padded with space
  ### that would open a gap between the two rows.
  labelled <- nzchar(lab_a) || nzchar(lab_b)
  span <- max(r1, r2) + d / 2
  
  ### mtext positions are in units of one line at cex 1, so a title drawn at
  ### cex 2.5 is two and a half units tall. Its line, and the margin that has
  ### to hold it, are therefore computed from the sizes rather than fixed,
  ### which is what let the title and the count line touch before.
  note_line  <- 1.0
  title_line <- note_line + cex_note * 1.1 + cex_title * 1.15
  top_mar    <- title_line + cex_title * 1.1 + 0.6
  par(mar = c(0.4, 0.4, top_mar, 0.4))
  plot(NA, xlim = c(-span * 1.18, span * 1.18),
       ylim = c(if (labelled) -span * 2.60 else -span * 1.35, span * 1.06),
       asp = 1, axes = FALSE, xlab = "", ylab = "")
  
  ### each circle is outlined in its own colour and filled with a pale wash of
  ### it, so the overlap reads as the darker region where the washes cross
  fill <- function(col) if (col == "black") adjustcolor("grey55", 0.22)
  else adjustcolor(col, 0.20)
  th <- seq(0, 2 * pi, length.out = 400)
  polygon(-d / 2 + r1 * cos(th), r1 * sin(th), col = fill(col_a),
          border = col_a, lwd = 3.2)
  polygon( d / 2 + r2 * cos(th), r2 * sin(th), col = fill(col_b),
           border = col_b, lwd = 3.2)
  
  ### Both labels are stacked below the circles, centred, rather than placed
  ### under their own circle. With high sharing the centres sit close together,
  ### so side by side labels collide; stacking always fits and keeps the two
  ### comparisons laid out identically.
  y0 <- -max(r1, r2) - span * 0.34
  ### mtext's cex is absolute, while text's is multiplied by par("cex"), which a
  ### layout sets to 0.66. Dividing by par("cex") makes these labels the same
  ### size as the notes and titles above, which are drawn with mtext.
  lab_cex <- cex_lab / par("cex")
  gap <- strheight("Ag", cex = lab_cex) * 4.4     ### two lines plus a clear gap
  if (nzchar(lab_a)) text(0, y0,       lab_a, adj = c(0.5, 1), cex = lab_cex, col = col_a)
  if (nzchar(lab_b)) text(0, y0 - gap, lab_b, adj = c(0.5, 1), cex = lab_cex, col = col_b)
  
  if (nzchar(title)) mtext(title, side = 3, line = title_line, cex = cex_title)
  if (nzchar(note))  mtext(note,  side = 3, line = note_line, cex = cex_note,
                           col = "grey30")
}


################################################################################
### DATA
################################################################################

sh  <- read.csv(SHARE_CSV, stringsAsFactors = FALSE)
ind <- read.delim(IND_TSV, stringsAsFactors = FALSE)
ind$county <- ifelse(ind$county %in% c("SanDiego", "San Diego"), "San Diego", "Riverside")

### Use the equal sample size rows. The number of sites variable in a group
### rises with the number of individuals sampled, so the unsubsampled rows
### would make the larger group look more variable for that reason alone.
sh <- sh[sh$subsampled %in% c(TRUE, "TRUE"), ]
stopifnot(nrow(sh) > 0)

members <- list(
  "Riverside"     = ind$county == "Riverside",
  "SanDiego"      = ind$county == "San Diego",
  "RiversideLow"  = ind$county == "Riverside" & ind$elevation_group == "Low",
  "RiversideHigh" = ind$county == "Riverside" & ind$elevation_group == "High")
### Circles are outlined in colour and washed with a pale version of it. The
### elevation comparison colours them
### orange for low and blue for high, matching the warm to cool logic of the
### other figures; the county comparison is not an elevational contrast, so its
### circles are black.
GCOL <- c(Riverside     = "black",
          SanDiego      = "black",
          RiversideLow  = "#D2691E",
          RiversideHigh = "#2C6FA8")
stopifnot(all(names(members) %in% names(GCOL)))

get_row <- function(cmp, grp) {
  r <- sh[sh$comparison == cmp & sh$group == grp, ]
  if (!nrow(r)) stop("no row for ", grp, " in comparison ", cmp)
  r[1, ]
}

### counts run to millions, and every site counted here is a biallelic SNP,
### since indels and multiallelic sites were excluded from the variant set
millions <- function(v) sprintf("%.2f M SNPs", v / 1e6)


### figure_common.R holds save_fig, which writes every figure as a PDF and a
### JPEG, and sits beside this script.
SCRIPT_DIR <- local({
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(sub("^--file=", "", a[1])) else "local_r_scripts"
})
source(file.path(Sys.getenv("SCRIPT_DIR", SCRIPT_DIR), "figure_common.R"))

################################################################################
### PANELS
################################################################################

### the four hypotheses, from made-up numbers chosen to look like themselves
expectation <- function(kind) {
  ### The union is 100 in every panel, so all four show the same total pool of
  ### SNPs divided differently. Circle sizes then follow from how much each
  ### pair shares rather than from arbitrary choices: two groups that share
  ### little must each hold a smaller share of a fixed total.
  H <- switch(kind,
              identical = list(100.0, 100.0, 100, "Identical",
                               "no differentiation"),
              partial   = list( 77.5,  77.5,  55, "Partial overlap",
                                "each retains private SNPs"),
              distinct  = list( 53.0,  53.0,   6, "Distinct",
                                "few shared SNPs"),
              subset    = list(100.0,  35.0,  35, "Nested subset",
                               "founder-event prediction"))
  stopifnot(isTRUE(all.equal(H[[1]] + H[[2]] - H[[3]], 100)))
  draw_pair(H[[1]], H[[2]], H[[3]], "black", "black",
            title = H[[4]], note = H[[5]], cex_lab = CEX_SMALL,
            cex_title = CEX_BIG, cex_note = CEX_SMALL)
}

### the largest group in either comparison, so both data panels share a scale
REF <- max(sh$n_variable)

draw_comparison <- function(spec) {
  ra <- get_row(spec$cmp, spec$groups[1])
  rb <- get_row(spec$cmp, spec$groups[2])
  stopifnot(isTRUE(all.equal(ra$n_shared, rb$n_shared)))
  draw_pair(ra$n_variable, rb$n_variable, ra$n_shared, ref = REF,
            GCOL[spec$groups[1]], GCOL[spec$groups[2]],
            lab_a = sprintf("%s\n%s", spec$labels[1], millions(ra$n_variable)),
            lab_b = sprintf("%s\n%s", spec$labels[2], millions(rb$n_variable)),
            title = spec$title,
            note  = sprintf("%.2f M shared, %.2f M and %.2f M private",
                            ra$n_shared / 1e6, ra$n_private / 1e6,
                            rb$n_private / 1e6))
}

draw_all <- function() {
  ### the lower row carries taller panels, since its circles sit above two
  ### lines of labels
  layout(matrix(c(1, 2, 3, 4, 5, 5, 6, 6), nrow = 2, byrow = TRUE),
         heights = c(1, 1.35))
  for (k in c("identical", "partial", "distinct", "subset")) expectation(k)
  for (spec in COMPARISONS) draw_comparison(spec)
  layout(1)
}

save_fig(file.path(FIG_DIR, "quino_variant_sharing"), 16, 10.0, draw_all)

### the two data panels on their own, for presentations
for (i in seq_along(COMPARISONS)) {
  local({
    j  <- i
    nm <- c("counties", "elevation")[j]
    save_fig(file.path(PANEL_DIR, paste0("quino_variant_sharing_", nm)), 7.6, 6.6,
             function() draw_comparison(COMPARISONS[[j]]))
  })
}

### and the four expectations on their own
save_fig(file.path(PANEL_DIR, "quino_variant_sharing_expectations"), 16, 5.2, function() {
  par(mfrow = c(1, 4))
  for (k in c("identical", "partial", "distinct", "subset")) expectation(k)
  par(mfrow = c(1, 1))
})

cat("Wrote", file.path(FIG_DIR, "quino_variant_sharing"), ".pdf and .jpg\n")
cat("Wrote panel files to", PANEL_DIR, "\n")