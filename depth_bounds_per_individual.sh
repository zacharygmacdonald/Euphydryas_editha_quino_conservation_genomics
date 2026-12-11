#!/usr/bin/env bash
# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize and format this script.

# ============================================================
#  depth_bounds_per_individual.sh. Quino sample list and per-individual depth bounds.
# First script of the pipeline. Everything downstream reads either the raw
# all-sites call set or outputs, and writes only to outputs, so the
# original pipeline and its running jobs are untouched.
# SAMPLE LIST. Built here from the metadata rather than read from an earlier
# output: Quino localities (location_ID beginning with Q), excluding rows
# marked TRUE in the exclude column. Exactly 59 are expected; any other
# number stops the script. The metadata is quoted CSV with CRLF line endings,
# and exclude_reason contains commas inside quotes, so it is read with
# Python's csv module rather than split on commas. Any exclude value other
# than TRUE or FALSE stops the script, so a typo cannot silently keep an
# excluded individual.
# DEPTH BOUNDS. One pair of bounds per individual, genome-wide. Realised depth
# varies several fold among individuals, so a pooled bound would mask
# legitimate calls in poorly covered genomes and admit paralogous ones in
# well covered genomes. The lower bound is that individual's 1st percentile,
# floored at 5x, below which a heterozygote is too often called homozygous.
# The upper bound is its 99th percentile. Percentiles are nearest rank: the
# smallest depth d such that at least p% of the sampled depths are <= d.
# Both bounds are inclusive: genotype_and_site_filters.sh keeps a genotype when min_dp <= DP <= max_dp.
# The bounds are applied genotype by genotype in genotype_and_site_filters.sh, so each individual is
# masked against its own distribution. FORMAT/DP is used because that is the
# field genotype_and_site_filters.sh masks on; at invariant records it is the depth GATK carries over
# from the gVCF block.
# SAMPLING. Depth is read in 1 kb windows spaced every 50 kb along each
# autosome, about 2% of the genome, spread evenly rather than concentrated.
# Windows are read through the index, so only those regions are
# decompressed. Where a position has more than one record, only the first is
# used, so no position is counted twice. bcftools also returns records that
# start before a window but overlap it, such as deletions; those are skipped,
# so every sampled position lies inside a window. Zero and missing depth are
# excluded, so unmappable sequence does not drag the distribution down.
# chrZ is not genotyped and is skipped.
# Depths are accumulated as per-individual histograms rather than stored and
# sorted, so memory stays small however many positions are sampled.
# Sample names are read from the header bcftools writes with -H, so each
# column is matched to the individual bcftools actually placed there
# (bcftools query -S returns samples in the order of the list, not the VCF).
# FAILURE. Every output is first written to a temporary directory and moved
# into place only after all checks pass, so a failed run leaves the previous
# outputs untouched. bcftools 1.22 query -R treats a corrupt or truncated
# BGZF block as the end of the file: it prints an error but exits 0, so the
# script would carry on with part of a chromosome. Its stderr is therefore
# captured per chromosome, and any message at all stops the script.
# environment (for example ALLSITES, FAI, META, OUTPUTS, EXPECT, NAUTO, WIN) so the
# same script can be pointed at a subset. The defaults are the production
# values.
# OUTPUTS
#   outputs/quino_keep.txt          the 59 individuals, one per line
#   outputs/depth/sample_regions/   sampled windows, one file per autosome
#   outputs/depth/depth_bounds.tsv  one row per individual
# ============================================================


set -euo pipefail
BASE="${BASE:-..}"   # project root; override with BASE=/path
ALLSITES="${ALLSITES:-${BASE}/all_sites}"
CHROMS="${CHROMS:-${ALLSITES}/chromosomes.txt}"
FAI="${FAI:-${BASE}/reference/ilEupEdit1.0.hap1.fna.fai}"
META="${META:-${BASE}/Euphydryas_metadata_vcf_order.csv}"

OUTPUTS="${OUTPUTS:-${BASE}/outputs}"
KEEP="${OUTPUTS}/quino_keep.txt"
OUTDIR="${OUTPUTS}/depth"
REGDIR="${OUTDIR}/sample_regions"
BOUNDS="${OUTDIR}/depth_bounds.tsv"

EXPECT="${EXPECT:-59}"                 # Quino individuals after missingness and relatedness exclusions
NAUTO="${NAUTO:-30}"                   # autosomes expected in the chromosome list
LOW_PCT="${LOW_PCT:-1}"                # lower percentile of each individual's depth distribution
HIGH_PCT="${HIGH_PCT:-99}"             # upper percentile
MINDP_FLOOR="${MINDP_FLOOR:-5}"        # absolute lower bound, overriding the percentile if higher
WIN="${WIN:-1000}"                     # bp per sampled window
STEP="${STEP:-50000}"                  # bp between window starts
OFFSET="${OFFSET:-25001}"              # first window start
MIN_SAMPLED="${MIN_SAMPLED:-1000000}"  # fewest nonzero depths accepted per individual

echo "Started: $(date)"
echo "Host:    $(hostname)"

command -v bcftools > /dev/null 2>&1 || { echo "ERROR: bcftools not on PATH"; exit 1; }
command -v python3  > /dev/null 2>&1 || { echo "ERROR: python3 not on PATH"; exit 1; }
for F in "${CHROMS}" "${FAI}" "${META}"; do
    [[ -s "$F" ]] || { echo "ERROR: missing $F"; exit 1; }
done

mkdir -p "${OUTDIR}"
WORK=$(mktemp -d "${OUTDIR}/.work.XXXXXX")
trap 'rm -rf "${WORK}"' EXIT
mkdir -p "${WORK}/sample_regions"

# ------------------------------------------------------------
# Sample list
# ------------------------------------------------------------

python3 - "${META}" "${WORK}/quino_keep.txt" <<'PY'
import csv, sys
meta, out = sys.argv[1], sys.argv[2]
with open(meta, newline='', encoding='utf-8-sig') as f:
    rows = list(csv.reader(f))
hdr = [h.strip() for h in rows[0]]
cols = {}
for name in ('sample', 'location_ID', 'exclude'):
    hits = [i for i, h in enumerate(hdr) if h == name]
    if len(hits) != 1:
        sys.exit(f"ERROR: column {name} found {len(hits)} times in {meta}")
    cols[name] = hits[0]
print(f"columns (1-based): sample={cols['sample']+1} location_ID={cols['location_ID']+1} exclude={cols['exclude']+1}")
keep = []
for n, r in enumerate(rows[1:], start=2):
    if not any(x.strip() for x in r):
        continue
    if len(r) != len(hdr):
        sys.exit(f"ERROR: line {n} has {len(r)} fields, header has {len(hdr)}")
    s, loc, ex = (r[cols[k]].strip() for k in ('sample', 'location_ID', 'exclude'))
    if ex not in ('TRUE', 'FALSE'):
        sys.exit(f"ERROR: line {n} exclude value '{ex}' is not TRUE or FALSE")
    if loc.startswith('Q') and ex != 'TRUE':
        keep.append(s)
with open(out, 'w') as f:
    f.write(''.join(s + '\n' for s in keep))
PY

NKEEP=$(wc -l < "${WORK}/quino_keep.txt")
NUNIQ=$(sort -u "${WORK}/quino_keep.txt" | wc -l)
echo "Quino individuals: ${NKEEP}"
[[ "${NKEEP}" -eq "${EXPECT}" ]] || { echo "ERROR: expected ${EXPECT}"; exit 1; }
[[ "${NUNIQ}" -eq "${NKEEP}" ]]  || { echo "ERROR: duplicate names in the sample list"; exit 1; }

# ------------------------------------------------------------
# Chromosome list and sampled windows, one file per autosome. Tab-delimited
# regions files are read by bcftools as 1-based and inclusive. Every VCF must
# carry every kept individual.
# ------------------------------------------------------------

NCHR=0
while read -r CHRNAME SCAF REST; do
    CHRNAME="${CHRNAME%$'\r'}"; SCAF="${SCAF%$'\r'}"
    [[ -z "${CHRNAME}" || "${CHRNAME}" == "chrZ" ]] && continue
    LEN=$(awk -v s="${SCAF}" '$1 == s {print $2; exit}' "${FAI}")
    [[ -n "${LEN}" ]] || { echo "ERROR: ${SCAF} not in ${FAI}"; exit 1; }
    V="${ALLSITES}/${CHRNAME}.all_sites.vcf.gz"
    [[ -s "${V}" && -s "${V}.tbi" ]] || { echo "ERROR: missing ${V} or its index"; exit 1; }
    bcftools query -l "${V}" > "${WORK}/insample.txt"
    NABS=$( { grep -vxFf "${WORK}/insample.txt" "${WORK}/quino_keep.txt" || true; } | wc -l)
    if [[ "${NABS}" -ne 0 ]]; then
        echo "ERROR: ${NABS} individuals absent from ${V}:"
        grep -vxFf "${WORK}/insample.txt" "${WORK}/quino_keep.txt" || true
        exit 1
    fi
    awk -v s="${SCAF}" -v L="${LEN}" -v w="${WIN}" -v st="${STEP}" -v o="${OFFSET}" \
        'BEGIN { for (p = o; p + w - 1 <= L; p += st) printf "%s\t%d\t%d\n", s, p, p + w - 1 }' \
        > "${WORK}/sample_regions/${CHRNAME}.tsv"
    [[ -s "${WORK}/sample_regions/${CHRNAME}.tsv" ]] || { echo "ERROR: no windows fit on ${CHRNAME}"; exit 1; }
    echo "${CHRNAME} ${SCAF}" >> "${WORK}/autosomes.txt"
    NCHR=$((NCHR + 1))
done < "${CHROMS}"

NWIN=$(cat "${WORK}"/sample_regions/*.tsv | wc -l)
echo "autosomes: ${NCHR}, windows: ${NWIN}, positions targeted: $((NWIN * WIN))"
echo "all ${NKEEP} individuals present in every autosome VCF"
[[ "${NCHR}" -eq "${NAUTO}" ]] || { echo "ERROR: expected ${NAUTO} autosomes"; exit 1; }

# ------------------------------------------------------------
# Depth histograms and bounds. Progress goes to the.err log, since stdout
# of the loop feeds the awk.
# ------------------------------------------------------------

echo
echo "reading depths"

while read -r CHRNAME SCAF; do
    bcftools query -H -S "${WORK}/quino_keep.txt" -R "${WORK}/sample_regions/${CHRNAME}.tsv" \
        -f '%CHROM\t%POS[\t%DP]\n' "${ALLSITES}/${CHRNAME}.all_sites.vcf.gz" \
        2> "${WORK}/bcftools_${CHRNAME}.err"
    if [[ -s "${WORK}/bcftools_${CHRNAME}.err" ]]; then
        echo "ERROR: bcftools reported problems reading ${CHRNAME}:" >&2
        cat "${WORK}/bcftools_${CHRNAME}.err" >&2
        exit 1
    fi
    echo "  ${CHRNAME} read $(date +%T)" >&2
done < "${WORK}/autosomes.txt" \
  | awk -F'\t' -v lp="${LOW_PCT}" -v hp="${HIGH_PCT}" -v floor="${MINDP_FLOOR}" \
        -v off="${OFFSET}" -v st="${STEP}" -v w="${WIN}" '
      function rank(m, p,   r) { r = m * p / 100; r = (r == int(r)) ? r : int(r) + 1; return (r < 1 ? 1 : r) }
      /^#/ {
        nh++
        for (i = 3; i <= NF; i++) {
          s = $i; sub(/^\[[0-9]+\]/, "", s); sub(/:DP$/, "", s)
          if (nh == 1) nm[i - 2] = s
          else if (nm[i - 2] != s) {
            print "ERROR: sample order differs between chromosomes" > "/dev/stderr"
            bad = 1; exit 1
          }
        }
        if (nh == 1) n = NF - 2
        else if (NF - 2 != n) { print "ERROR: sample count differs between chromosomes" > "/dev/stderr"; bad = 1; exit 1 }
        next
      }
      {
        if (NF - 2 != n) { print "ERROR: record with " (NF - 2) " depth columns, expected " n > "/dev/stderr"; bad = 1; exit 1 }
        q = $2 - off
        if (q < 0 || q % st >= w) { nout++; next }
        if ($1 == lastc && $2 == lastp) { ndup++; next }
        lastc = $1; lastp = $2; npos++
        for (i = 3; i <= NF; i++) {
          d = $i
          if (d == "." || d + 0 <= 0) continue
          j = i - 2; d = int(d)
          h[j, d]++; c[j]++; sm[j] += d
          if (d > mx[j]) mx[j] = d
        }
      }
      END {
        if (bad) exit 1
        printf "positions sampled: %d, duplicate records skipped: %d, records outside windows skipped: %d\n", npos, ndup, nout > "/dev/stderr"
        printf "sample\tn_sampled\tmean_depth\tmedian_depth\tp_low\tp_high\tmin_dp\tmax_dp\tfrac_below\tfrac_above\n"
        for (j = 1; j <= n; j++) {
          m = c[j]
          if (m == 0) { printf "%s\t0\t0\t0\t0\t0\t0\t0\t0\t0\n", nm[j]; continue }
          rl = rank(m, lp); rm = rank(m, 50); rh = rank(m, hp)
          cum = 0; pl = 0; pm = 0; ph = 0
          for (d = 1; d <= mx[j]; d++) {
            cum += h[j, d]
            if (!pl && cum >= rl) pl = d
            if (!pm && cum >= rm) pm = d
            if (!ph && cum >= rh) { ph = d; break }
          }
          lo = (pl < floor ? floor : pl); hi = ph
          below = 0; above = 0
          for (d = 1; d <= mx[j]; d++) {
            if (d < lo) below += h[j, d]
            if (d > hi) above += h[j, d]
          }
          printf "%s\t%d\t%.2f\t%d\t%d\t%d\t%d\t%d\t%.4f\t%.4f\n",
                 nm[j], m, sm[j] / m, pm, pl, ph, lo, hi, below / m, above / m
        }
      }' > "${WORK}/depth_bounds.tsv"

# ------------------------------------------------------------
# Checks
# ------------------------------------------------------------

NROW=$(( $(wc -l < "${WORK}/depth_bounds.tsv") - 1 ))
[[ "${NROW}" -eq "${NKEEP}" ]] || { echo "ERROR: bounds for ${NROW} of ${NKEEP} individuals"; exit 1; }

if ! diff <(awk 'NR>1 {print $1}' "${WORK}/depth_bounds.tsv" | sort) <(sort "${WORK}/quino_keep.txt") > /dev/null; then
    echo "ERROR: individuals in the bounds file do not match the sample list"; exit 1
fi

NLOW=$(awk -v m="${MIN_SAMPLED}" 'NR>1 && $2 < m' "${WORK}/depth_bounds.tsv" | wc -l)
if [[ "${NLOW}" -ne 0 ]]; then
    echo "ERROR: ${NLOW} individuals have fewer than ${MIN_SAMPLED} sampled depths:"
    awk -v m="${MIN_SAMPLED}" 'NR>1 && $2 < m' "${WORK}/depth_bounds.tsv"
    exit 1
fi

NINV=$(awk 'NR>1 && $7 >= $8' "${WORK}/depth_bounds.tsv" | wc -l)
if [[ "${NINV}" -ne 0 ]]; then
    echo "ERROR: ${NINV} individuals have a floor at or above their ceiling:"
    awk 'NR>1 && $7 >= $8' "${WORK}/depth_bounds.tsv"
    exit 1
fi

# ------------------------------------------------------------
# All checks passed: move outputs into place. The old regions directory is
# replaced whole, so no windows from an earlier run with other parameters
# remain beside the new ones.
# ------------------------------------------------------------

mkdir -p "${OUTPUTS}"
rm -rf "${REGDIR}"
mv "${WORK}/sample_regions" "${REGDIR}"
mv "${WORK}/quino_keep.txt" "${KEEP}"
mv "${WORK}/depth_bounds.tsv" "${BOUNDS}"

# ------------------------------------------------------------
# Summary. Strict mode is off here, since head closing a pipe early is
# harmless in a report but would stop the script under pipefail.
# ------------------------------------------------------------

set +eu +o pipefail

echo
echo "depth bounds written for ${NROW} individuals"
echo
echo "  five with lowest mean depth:"
awk 'NR>1' "${BOUNDS}" | sort -t$'\t' -k3,3n | head -5 \
  | awk -F'\t' '{printf "    %-24s mean %6.2f  bounds %d to %d\n", $1, $3, $7, $8}'
echo "  five with highest:"
awk 'NR>1' "${BOUNDS}" | sort -t$'\t' -k3,3nr | head -5 \
  | awk -F'\t' '{printf "    %-24s mean %6.2f  bounds %d to %d\n", $1, $3, $7, $8}'
echo
echo "  ceiling as a multiple of the mean:"
awk -F'\t' 'NR>1 {printf "%.3f\n", $8/$3}' "${BOUNDS}" | sort -n \
  | awk '{a[NR]=$1} END {printf "    min %.2f  median %.2f  max %.2f\n", a[1], a[int((NR+1)/2)], a[NR]}'
echo "  fraction of sampled depths below the floor, and above the ceiling:"
awk -F'\t' 'NR>1 {b+=$9; a+=$10; if (NR==2 || $9>mb) mb=$9; if (NR==2 || $10>ma) ma=$10}
     END {printf "    below: mean %.4f  max %.4f\n    above: mean %.4f  max %.4f\n", b/(NR-1), mb, a/(NR-1), ma}' "${BOUNDS}"

echo
echo "Wrote ${KEEP}"
echo "Wrote ${REGDIR}"
echo "Wrote ${BOUNDS}"
echo "Finished: $(date)"
