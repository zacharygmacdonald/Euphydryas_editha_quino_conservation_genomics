#!/usr/bin/env bash
# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# callable_sites_and_heterozygosity.sh. Counts each individual's callable sites, heterozygous, homozygous reference, and homozygous alternate genotypes per autosome, writes its exact callable intervals as BED files, and sums the counts into genome-wide heterozygosity (het / callable).
#
# Inputs:  $OUT_DIR/masked/<chr>.quino_masked.vcf.gz (+.tbi) and $OUT_DIR/masked/stats/<chr>.genotypes.tsv (from genotype_and_site_filters.sh), $KEEP (default <repo>/inputs/sample_list_quino.txt), ${REFERENCE}.fai, <repo>/inputs/chromosomes.txt
# Outputs: $OUT_DIR/callable/counts/<chr>.callable_het.tsv (per autosome), $OUT_DIR/callable/bed/<sample>.<chr>.bed (per individual, per autosome), $OUT_DIR/callable/heterozygosity.tsv (genome-wide)
# Usage:   bash callable_sites_and_heterozygosity.sh [chromosome | combine]   (with no argument, every autosome in inputs/chromosomes.txt in turn, chrZ skipped, then combine)

# All masking (depth bounds, GQ, non-SNP alleles, QUAL, duplicate positions)
# is applied once in genotype_and_site_filters.sh, so a genotype that survives
# there is callable, and nothing is re-filtered here.
#
# Definitions:
#   callable   a non-missing genotype in genotype_and_site_filters.sh output
#   het        two different alleles, including 0/2 and 1/2. Counting only
#              0/1 would miss heterozygotes at sites that are multiallelic
#              in Quino
#   hom_alt    two copies of the same non-reference allele
# Heterozygosity is het / callable. It is a ratio, so it is summed over the
# genome, not averaged over chromosomes. A run with a chromosome argument
# writes counts for that autosome; "combine" (run once, after every autosome)
# sums them into the genome-wide table and checks that all autosomes are
# present.
#
# Callable intervals. One BED per individual per autosome, 0-based and
# half-open, contiguous callable positions merged. BCFtools/RoH has no mask
# argument, so runs_of_homozygosity.sh restricts each individual to its own
# intervals; psmc_select_individuals.sh uses the per-autosome counts.
#
# Checks. The masked call set holds one record per position and single-base
# alleles only; anything else means the input is not output of
# genotype_and_site_filters.sh, and stops the run. Each individual's callable
# count must equal the "kept" count genotype_and_site_filters.sh wrote for
# that chromosome, and the summed length of its BED intervals must equal its
# callable count. bcftools stderr is captured, since bcftools 1.22 can report
# a read error and exit 0. Outputs are written to a temporary directory and
# moved into place only after all checks pass.
#
# Settings can be overridden from the environment: KEEP, NAUTO, and EXPECT.
# The defaults are the values used for the published results.


set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DATA_DIR="${DATA_DIR:-${REPO}/data}"
OUT_DIR="${OUT_DIR:-${REPO}/results}"
REFERENCE="${REFERENCE:-${DATA_DIR}/reference/ilEupEdit1.0.hap1.fna}"
CHROMS="${REPO}/inputs/chromosomes.txt"
FAI="${REFERENCE}.fai"
KEEP="${KEEP:-${REPO}/inputs/sample_list_quino.txt}"
MASK_DIR="${OUT_DIR}/masked"
CALL_DIR="${OUT_DIR}/callable"
NAUTO="${NAUTO:-30}"
EXPECT="${EXPECT:-59}"

# With no argument, process every autosome in the list in turn, stopping at
# the first failure, then combine. "combine" as the argument runs only the
# combining step; any other argument names one autosome.
if [[ $# -eq 0 ]]; then
    [[ -s "${CHROMS}" ]] || { echo "ERROR: missing ${CHROMS}"; exit 1; }
    for C in $(awk '{sub(/\r$/, "")} NF && $1 != "chrZ" {print $1}' "${CHROMS}"); do
        bash "${BASH_SOURCE[0]}" "${C}" || { echo "ERROR: ${C} failed"; exit 1; }
    done
    bash "${BASH_SOURCE[0]}" combine || { echo "ERROR: combine failed"; exit 1; }
    exit 0
fi
if [[ "$1" == "combine" ]]; then
    MODE=combine
else
    MODE=chrom
    CHRNAME="$1"
fi

echo "Started: $(date)"

command -v bcftools > /dev/null 2>&1 || { echo "ERROR: bcftools not on PATH"; exit 1; }
for F in "${CHROMS}" "${KEEP}" "${FAI}"; do
    [[ -s "$F" ]] || { echo "ERROR: missing $F"; exit 1; }
done
NKEEP=$(wc -l < "${KEEP}")
[[ "${NKEEP}" -eq "${EXPECT}" ]] || { echo "ERROR: ${KEEP} has ${NKEEP} names, expected ${EXPECT}"; exit 1; }

mkdir -p "${CALL_DIR}/counts" "${CALL_DIR}/bed"
WORK=$(mktemp -d "${CALL_DIR}/.work.XXXXXX")
trap 'rm -rf "${WORK}"' EXIT

# Autosomes in list order, chrZ skipped
awk '{sub(/\r$/, "")} NF && $1 != "chrZ" {print $1 "\t" $2}' "${CHROMS}" > "${WORK}/autosomes.tsv"

# combine: genome-wide table from the per-autosome counts

if [[ "${MODE}" == "combine" ]]; then
    NA=$(wc -l < "${WORK}/autosomes.tsv")
    [[ "${NA}" -eq "${NAUTO}" ]] || { echo "ERROR: ${NA} autosomes in ${CHROMS}, expected ${NAUTO}"; exit 1; }
    FILES=()
    while read -r C S; do
        F="${CALL_DIR}/counts/${C}.callable_het.tsv"
        [[ -s "${F}" ]] || { echo "ERROR: missing ${F}; has every autosome been processed?"; exit 1; }
        FILES+=("${F}")
    done < "${WORK}/autosomes.tsv"
    AUTOLEN=$(awk 'NR==FNR {s[$2]; next} ($1 in s) {t += $2} END {print t + 0}' "${WORK}/autosomes.tsv" "${FAI}")
    NFAI=$(awk 'NR==FNR {s[$2]; next} ($1 in s) {n++} END {print n + 0}' "${WORK}/autosomes.tsv" "${FAI}")
    [[ "${NFAI}" -eq "${NAUTO}" ]] || { echo "ERROR: ${NFAI} of ${NAUTO} autosomes found in ${FAI}"; exit 1; }

    awk -F'\t' -v OFS='\t' -v L="${AUTOLEN}" -v nf="${#FILES[@]}" -v keep="${KEEP}" '
        BEGIN { while ((getline s < keep) > 0) k[s] }
        FNR == 1 {
            nfile++
            if ($0 != "sample\tcallable\thet\thom_ref\thom_alt\thet_per_callable") { print "ERROR: unexpected header in " FILENAME > "/dev/stderr"; bad = 1; exit 1 }
            next
        }
        {
            if (!($1 in k)) { print "ERROR: " $1 " in " FILENAME " is not in the keep list" > "/dev/stderr"; bad = 1; exit 1 }
            seen[$1]++; c[$1] += $2; h[$1] += $3; r[$1] += $4; a[$1] += $5
        }
        END {
            if (bad) exit 1
            for (s in k) if (seen[s] != nf) { print "ERROR: " s " appears in " seen[s] + 0 " of " nf " files" > "/dev/stderr"; exit 1 }
            print "sample", "callable", "het", "hom_ref", "hom_alt", "het_per_callable", "callable_fraction"
            for (s in k) printf "%s\t%d\t%d\t%d\t%d\t%.8f\t%.6f\n", s, c[s], h[s], r[s], a[s], (c[s] ? h[s] / c[s] : 0), c[s] / L
        }' "${FILES[@]}" | { read -r H; echo "${H}"; sort; } > "${WORK}/heterozygosity.tsv"

    NROW=$(( $(wc -l < "${WORK}/heterozygosity.tsv") - 1 ))
    [[ "${NROW}" -eq "${NKEEP}" ]] || { echo "ERROR: ${NROW} rows, expected ${NKEEP}"; exit 1; }
    mv "${WORK}/heterozygosity.tsv" "${CALL_DIR}/heterozygosity.tsv"

    set +eu +o pipefail
    echo
    echo "autosomes combined: ${#FILES[@]}, autosome length ${AUTOLEN} bp"
    awk -F'\t' 'NR>1 {c+=$2; h+=$3; n++; if (n==1 || $6>mx) {mx=$6; mxs=$1}; if (n==1 || $6<mn) {mn=$6; mns=$1}}
         END {printf "individuals %d; mean callable %.0f bp; pooled het/callable %.6f\nhighest %s %.6f\nlowest  %s %.6f\n", n, c/n, h/c, mxs, mx, mns, mn}' \
        "${CALL_DIR}/heterozygosity.tsv"
    echo "Wrote ${CALL_DIR}/heterozygosity.tsv"
    echo "Finished: $(date)"
    exit 0
fi

# One autosome

[[ "${CHRNAME}" != "chrZ" ]] || { echo "ERROR: chrZ is not genotyped"; exit 1; }
SCAF=$(awk -v c="${CHRNAME}" '$1 == c {print $2}' "${WORK}/autosomes.tsv")
[[ -n "${SCAF}" ]] || { echo "ERROR: ${CHRNAME} not in ${CHROMS}"; exit 1; }

IN="${MASK_DIR}/${CHRNAME}.quino_masked.vcf.gz"
GSTATS="${MASK_DIR}/stats/${CHRNAME}.genotypes.tsv"
for F in "${IN}" "${IN}.tbi" "${GSTATS}"; do
    [[ -s "$F" ]] || { echo "ERROR: missing $F"; exit 1; }
done
echo "Autosome: ${CHRNAME} (${SCAF})"

bcftools query -l "${IN}" > "${WORK}/samples.txt"
if ! diff <(sort "${WORK}/samples.txt") <(sort "${KEEP}") > /dev/null; then
    echo "ERROR: samples in ${IN} do not match ${KEEP}"; exit 1
fi

mkdir -p "${WORK}/bed"
echo "counting $(date +%T)"

set +e
bcftools query -H -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' "${IN}" 2> "${WORK}/e1.query" \
| awk -F'\t' -v OFS='\t' -v scaf="${SCAF}" -v chr="${CHRNAME}" -v beddir="${WORK}/bed" '
    function die(msg) { print "ERROR: " msg > "/dev/stderr"; failed = 1; exit 1 }
    function emit(k) { printf "%s\t%d\t%d\n", scaf, start[k] - 1, prev[k] > bed[k]; span[k] += prev[k] - start[k] + 1 }
    NR == 1 {
        for (i = 5; i <= NF; i++) {
            s = $i; sub(/^\[[0-9]+\]/, "", s); sub(/:GT$/, "", s)
            k = i - 4; name[k] = s; bed[k] = beddir "/" s "." chr ".bed"
            printf "" > bed[k]; start[k] = -1
        }
        n = NF - 4; next
    }
    {
        if (NF != n + 4) die("record at " $2 " has " NF - 4 " genotypes, expected " n)
        if ($1 != scaf) die("CHROM " $1 " is not " scaf)
        pos = $2 + 0
        if (pos <= last) die("position " pos " duplicated or out of order")
        last = pos
        if ($3 !~ /^[ACGT]$/ || ($4 != "." && $4 !~ /^[ACGT](,[ACGT])*$/)) die("non-SNP record at " pos ": " $3 " " $4)
        nrec++
        for (k = 1; k <= n; k++) {
            g = $(k + 4)
            if (g == "./." || g == ".|." || g == ".") ok = 0
            else {
                if (g !~ /^[0-9]+[\/|][0-9]+$/) die("unexpected genotype " g " at " pos)
                split(g, a, /[\/|]/)
                ok = 1; call[k]++
                if (a[1] != a[2]) het[k]++
                else if (a[1] == 0) hr[k]++
                else ha[k]++
            }
            if (ok) {
                if (start[k] < 0) { start[k] = pos; prev[k] = pos }
                else if (pos == prev[k] + 1) prev[k] = pos
                else { emit(k); start[k] = pos; prev[k] = pos }
            } else if (start[k] >= 0) { emit(k); start[k] = -1 }
        }
    }
    END {
        if (failed) exit 1
        print "sample", "callable", "het", "hom_ref", "hom_alt", "het_per_callable", "bed_span", "records"
        for (k = 1; k <= n; k++) {
            if (start[k] >= 0) emit(k)
            close(bed[k])
            printf "%s\t%d\t%d\t%d\t%d\t%.8f\t%d\t%d\n", name[k], call[k], het[k], hr[k], ha[k], (call[k] ? het[k] / call[k] : 0), span[k], nrec
        }
    }' > "${WORK}/raw_counts.tsv" 2> "${WORK}/e2.count"
PS=("${PIPESTATUS[@]}")
set -e

FAIL=0
for E in "${WORK}"/e*.*; do
    [[ -s "${E}" ]] && { echo "ERROR: stage ${E##*/} reported:"; cat "${E}"; FAIL=1; }
done
for i in "${!PS[@]}"; do
    [[ "${PS[$i]}" -eq 0 ]] || { echo "ERROR: pipeline stage $((i + 1)) exited ${PS[$i]}"; FAIL=1; }
done
[[ "${FAIL}" -eq 0 ]] || exit 1
echo "counted $(date +%T)"

# Checks

NROW=$(( $(wc -l < "${WORK}/raw_counts.tsv") - 1 ))
[[ "${NROW}" -eq "${NKEEP}" ]] || { echo "ERROR: counts for ${NROW} of ${NKEEP} individuals"; exit 1; }

# callable = summed BED span, per individual
NSPAN=$(awk -F'\t' 'NR>1 && $2 != $7' "${WORK}/raw_counts.tsv" | wc -l)
[[ "${NSPAN}" -eq 0 ]] || { echo "ERROR: BED span differs from callable count for ${NSPAN} individuals"; exit 1; }

# callable = the kept count genotype_and_site_filters.sh wrote, per individual
NDIFF=$(awk -F'\t' 'NR==FNR {if (FNR > 1) kept[$1] = $2; next}
                    FNR > 1 && (!($1 in kept) || kept[$1] != $2) {print}' "${GSTATS}" "${WORK}/raw_counts.tsv" | wc -l)
[[ "${NDIFF}" -eq 0 ]] || {
    echo "ERROR: callable counts differ from genotype_and_site_filters.sh kept counts for ${NDIFF} individuals:"
    awk -F'\t' 'NR==FNR {if (FNR > 1) kept[$1] = $2; next} FNR > 1 && kept[$1] != $2 {print $1, $2, kept[$1]}' "${GSTATS}" "${WORK}/raw_counts.tsv" | head
    exit 1; }

NBED=$(ls "${WORK}/bed" | wc -l)
[[ "${NBED}" -eq "${NKEEP}" ]] || { echo "ERROR: ${NBED} BED files, expected ${NKEEP}"; exit 1; }

cut -f1-6 "${WORK}/raw_counts.tsv" > "${WORK}/counts.tsv"

# All checks passed: move into place
for B in "${WORK}"/bed/*.bed; do mv "${B}" "${CALL_DIR}/bed/"; done
mv "${WORK}/counts.tsv" "${CALL_DIR}/counts/${CHRNAME}.callable_het.tsv"

set +eu +o pipefail
echo
echo "=== ${CHRNAME} ==="
SCAFLEN=$(awk -v s="${SCAF}" '$1 == s {print $2}' "${FAI}")
NREC=$(awk -F'\t' 'NR==2 {print $8}' "${WORK}/raw_counts.tsv")
awk -F'\t' -v L="${SCAFLEN}" -v r="${NREC}" 'NR>1 {c+=$2; h+=$3; n++} END {
      printf "individuals %d; records %d; mean callable %.0f bp (%.3f of %d); pooled het/callable %.6f\n", n, r, c/n, (c/n)/L, L, (c ? h/c : 0) }' \
    "${CALL_DIR}/counts/${CHRNAME}.callable_het.tsv"
echo "Wrote ${CALL_DIR}/counts/${CHRNAME}.callable_het.tsv"
echo "Wrote ${NBED} BED files to ${CALL_DIR}/bed"
echo "Finished: $(date)"
