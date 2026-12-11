###  assisted_migration_append_null.R. Appends the null-test and founder-level columns to the
### assisted-migration combinations table, in place.
### IT ADDS COLUMNS AND CHANGES NOTHING ELSE. The existing columns are written
### back byte-identically, which is checked after assembly and before the file
### is replaced. The new values are matched on scenario, model and combination
### size, and left NA for size 1, which has no mixture and so no null.
### without these columns, so 36 has to follow it. The script refuses to run
### twice by detecting the columns already present.
### The file is assembled, verified, then moved into place, so a failure part
### way through cannot leave a half-written table where a good one was.
### Usage: Rscript assisted_migration_append_null.R DONOR_DIR
BASE <- Sys.getenv("BASE", "..")
args <- commandArgs(trailingOnly = TRUE)
DIR  <- if (length(args) >= 1) args[1] else file.path(BASE, "outputs/v2/donor_matching")
TARGET <- file.path(DIR, "quino_assisted_migration_combinations.csv")
NEW <- c("null_mean","null_lo","null_hi","p_value","founder_offset")

tab <- read.csv(TARGET, stringsAsFactors = FALSE, check.names = FALSE)
orig_cols <- names(tab)
if (any(NEW %in% orig_cols))
  stop("the table already carries ", paste(intersect(NEW, orig_cols), collapse = ", "),
       "; 36 has already been run on it")
nt <- read.csv(file.path(DIR, "donor_mixing_null_test.csv"), stringsAsFactors = FALSE)
fl <- read.csv(file.path(DIR, "donor_founder_level_offset.csv"), stringsAsFactors = FALSE)

key <- function(d) paste(d$scenario, d$model, d$combination_size, sep = "|")
k  <- key(tab); kn <- key(nt); kf <- key(fl)
if (anyDuplicated(kn)) stop("the null table has duplicate scenario/model/size keys")
if (anyDuplicated(kf)) stop("the founder table has duplicate scenario/model/size keys")

i <- match(k, kn); j <- match(k, kf)
### every size 2 and 3 row must match; size 1 must not
need <- tab$combination_size > 1
if (any(is.na(i[need]))) stop(sum(is.na(i[need])), " mixture rows have no null entry")
if (any(is.na(j[need]))) stop(sum(is.na(j[need])), " mixture rows have no founder entry")
if (any(!is.na(i[!need]))) stop("a size-1 row matched a null entry, which it should not")

out <- tab
out$null_mean      <- ifelse(need, nt$null_mean_pct[i],  NA_real_)
out$null_lo        <- ifelse(need, nt$null_lower95[i],   NA_real_)
out$null_hi        <- ifelse(need, nt$null_upper95[i],   NA_real_)
out$p_value        <- ifelse(need, nt$p_one_tailed[i],   NA_real_)
out$founder_offset <- ifelse(need, fl$founder_level_offset[j], NA_real_)

### the original columns must come back out unchanged, as text
tmp <- file.path(DIR, ".append.XXXXXX"); tmp <- tempfile(tmpdir = DIR, fileext = ".csv")
write.csv(out, tmp, row.names = FALSE)
back <- read.csv(tmp, stringsAsFactors = FALSE, check.names = FALSE)
if (!identical(names(back), c(orig_cols, NEW)))
  { unlink(tmp); stop("column names or order changed") }
for (cc in orig_cols) {
  a <- tab[[cc]]; b <- back[[cc]]
  same <- if (is.numeric(a)) isTRUE(all.equal(a, b, tolerance = 0)) else identical(as.character(a), as.character(b))
  if (!same) { unlink(tmp); stop("column ", cc, " changed") }
}
cat(sprintf("%d rows, %d original columns unchanged, %d appended\n",
            nrow(out), length(orig_cols), length(NEW)))
file.rename(tmp, TARGET)

cat("\n")
cat(sprintf("%-8s %-18s %4s %-14s %8s %9s | %8s %8s %8s %8s %8s\n",
            "scenario","model","size","localities","offset","reduction",
            "null_mean","null_lo","null_hi","p_value","founder"))
for (r in seq_len(nrow(out))) with(out[r, ],
  cat(sprintf("%-8s %-18s %4d %-14s %8.4f %8.1f%% | %8s %8s %8s %8s %8s\n",
      scenario, model, combination_size, localities, offset,
      percent_reduction_vs_best_single,
      ifelse(is.na(null_mean), "NA", sprintf("%.2f", null_mean)),
      ifelse(is.na(null_lo),   "NA", sprintf("%.2f", null_lo)),
      ifelse(is.na(null_hi),   "NA", sprintf("%.2f", null_hi)),
      ifelse(is.na(p_value),   "NA", sprintf("%.4f", p_value)),
      ifelse(is.na(founder_offset), "NA", sprintf("%.4f", founder_offset)))))
cat("\nWrote", TARGET, "\n")
