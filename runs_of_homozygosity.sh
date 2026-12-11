#!/usr/bin/env bash
# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize and format this script.

# ============================================================
#  runs_of_homozygosity.sh. Runs of homozygosity from the variant set (biallelic_snp_set_and_ld_pruning.sh) and the
# callable intervals (callable_sites_and_heterozygosity.sh).
# BCFtools/RoH rather than PLINK. It is a hidden Markov model on genotype
# likelihoods rather than a sliding window, so it accommodates variable
# marker density and missing data without the window size, threshold and
# gap parameters PLINK requires, all of which materially change the answer
# (Silva et al. 2024).
# TWO ANALYSES PER INDIVIDUAL, differing in which sites the HMM sees and in
# the denominator of F_ROH:
#   naive   run on the whole variant call set, with F_ROH computed against
#           the total length of the analysed autosomes.
#   masked  run only within that individual's callable intervals, with
#           F_ROH computed against that individual's callable span.
# THESE ARE NOT UPPER AND LOWER BOUNDS. Calling them that would assume the
# naive run stitches runs through
# uncovered sequence because it saw reference calls there. It cannot here:
# genotype_and_site_filters.sh sets every uncallable genotype to missing, so both analyses see almost
# the same informative markers. Measured over all 59 individuals, the summed
# run length differs between the two by under 1%, and masked F_ROH is a
# near-constant 1.69 times the naive value, which is just the mean ratio of
# autosome length to callable span (1.71). The two therefore differ in
# denominator, not in biology.
# WHICH DENOMINATOR. The callable span is the better estimate, and is
# reported first: F_ROH was defined against the autosomal length actually
# surveyed (McQuillan et al. 2008), and runs cannot be found in sequence
# that was never genotyped. The autosome-length version is kept beside it
# because much of the literature uses assembly length, and because it is one
# common yardstick for every individual, whereas callable span varies from
# 253 to 364 Mb here and correlates with sequencing depth (r = +0.89).
# Neither F_ROH correlates appreciably with depth (r = -0.14 and -0.07),
# so that variation does not appear to drive the estimates.
# RUN LENGTH IS THE PHYSICAL LENGTH OF THE SEGMENT, gaps included, since
# autozygosity is a property of the segment rather than of the subset of it
# that could be genotyped. Counting only callable base pairs inside a run
# would not be comparable with published F_ROH values.
# F_ROH IS ALSO REPORTED FOR RUNS OF AT LEAST 100 KB. Short runs reflect
# background linkage disequilibrium rather than recent common ancestry, and
# their detection is the most sensitive to marker density, so most studies
# apply a minimum length. Both totals are given: all runs, and runs of at
# least 100 kb.
# THREE MODES, because the two analyses cost very different amounts.
#   MODE=naive   one job. bcftools roh processes every sample in a single
#                pass, so the whole call set is read once rather than once
#                per individual.
#   MODE=masked  one array task per individual, since each mask differs.
#   MODE=combine one job, after the other two, writing the summary table.
#   MODE=resummarise rebuilds every summary from the bcftools output already
#                written, without rerunning the HMM, for when only the
#                summary definitions change.
# THE MASK IS APPLIED WITH -T, NOT -R. The callable intervals are
# genotype-level, so they are highly fragmented: about 15 million intervals
# per individual, against a few hundred thousand under a shared mask.
# -R seeks to each interval through the index, which at that count is far
# slower than one streaming pass with -T. bcftools reads a file whose name
# ends in.bed as 0-based and half-open, which is how callable_sites_and_heterozygosity.sh writes them; the
# concatenated mask therefore keeps the.bed suffix.
# ALLELE FREQUENCIES ARE ESTIMATED FROM ALL 59 INDIVIDUALS, NAMED IN A FILE.
# Passing "--estimate-AF -", meaning all samples, together with
# "-s <one individual>" does not do this. bcftools then reads only
# that one sample, so "all samples" becomes one individual, and the log reports
# "Number of --estimate-AF samples: 1", and 9.6 million of 13.1 million
# sites were skipped for having no allele frequency, in both the naive and
# the masked analysis. Passing the keep list to --estimate-AF instead gives
# 59 samples and no skipped sites. The script checks both numbers in the
# bcftools log and stops if either is wrong.
# Estimating frequencies from the sample is mildly circular; supplying
# external frequencies would require a source that does not exist for this
# subspecies. Under MODE=masked the estimate uses only the sites inside that
# individual's mask, so the two analyses do not share an estimate.
# FAILURE. bcftools stderr is captured, since bcftools 1.22 can report a
# read error and exit 0 (found in depth_bounds_per_individual.sh). Outputs are written to a temporary
# directory and moved into place only after all checks pass.
# (VCF, KEEP, BEDDIR, CHROMS, FAI, OUTDIR, SAMPLE, MODE, MIN_CALLABLE) so
# the same script can be pointed at one chromosome.
# OUTPUTS
#   outputs/roh/naive.txt                 bcftools roh output, all samples
#   outputs/roh/<sample>.masked.txt       bcftools roh output, one sample
#   outputs/roh/<sample>.callable.bed     the concatenated mask
#   outputs/roh/roh_summary.tsv           one row per sample and analysis
# ============================================================


set -euo pipefail
BASE="${BASE:-..}"   # project root; override with BASE=/path
VCF="${VCF:-${BASE}/outputs/variants/quino_variants.vcf.gz}"
KEEP="${KEEP:-${BASE}/outputs/quino_keep.txt}"
BEDDIR="${BEDDIR:-${BASE}/outputs/callable/bed}"
CHROMS="${CHROMS:-${BASE}/all_sites/chromosomes.txt}"
FAI="${FAI:-${BASE}/reference/ilEupEdit1.0.hap1.fna.fai}"
OUTDIR="${OUTDIR:-${BASE}/outputs/roh}"
MODE="${MODE:-masked}"

### Minimum phred-scaled quality for a run to be retained. The BCFtools
### documentation suggests filtering the raw output; 30 is conventional.
MINQUAL="${MINQUAL:-30}"

### Length classes. Long runs reflect recent common ancestry, short runs
### accumulate over many generations, so the distribution distinguishes a
### recent founding event from sustained small population size.
CLASS1=100000     # 100 kb
CLASS2=500000     # 500 kb
CLASS3=1000000    # 1 Mb

MIN_CALLABLE="${MIN_CALLABLE:-10000000}"

echo "Started: $(date)"
echo "Host:    $(hostname)"
echo "mode:    ${MODE}"

command -v bcftools > /dev/null 2>&1 || { echo "ERROR: bcftools not on PATH"; exit 1; }
for F in "${VCF}" "${KEEP}" "${CHROMS}" "${FAI}"; do
    [[ -s "$F" ]] || { echo "ERROR: missing $F"; exit 1; }
done
[[ -d "${BEDDIR}" ]] || { echo "ERROR: missing ${BEDDIR}"; exit 1; }
NKEEP=$(wc -l < "${KEEP}")

mkdir -p "${OUTDIR}"
WORK=$(mktemp -d "${OUTDIR}/.work.XXXXXX")
trap 'rm -rf "${WORK}"' EXIT

awk '{sub(/\r$/, "")} NF && $1 != "chrZ" {print $1 "\t" $2}' "${CHROMS}" > "${WORK}/autosomes.tsv"
AUTOLEN=$(awk 'NR==FNR {s[$2]; next} ($1 in s) {t += $2} END {print t + 0}' "${WORK}/autosomes.tsv" "${FAI}")
[[ "${AUTOLEN}" -gt 0 ]] || { echo "ERROR: no autosome lengths found in ${FAI}"; exit 1; }

# Checks the bcftools roh log: the allele frequency must come from all
# individuals in the keep list, and no site may be dropped for want of one.
check_af () {
    local E=$1 N
    N=$(awk -F': ' '/^Number of --estimate-AF samples/ {print $2}' "${E}")
    [[ "${N}" == "${NKEEP}" ]] || { echo "ERROR: allele frequency estimated from ${N:-no} samples, expected ${NKEEP}"; cat "${E}"; exit 1; }
    ### The line reads "... filtered/no AF/no alt/multiallelic/dup: a/b/c/d/e";
    ### the second value after the colon is the count with no allele frequency.
    awk '/^Number of lines filtered/ {sub(/^[^:]*: */, ""); split($0, v, "/"); exit (v[2] + 0 == 0 ? 0 : 1)}' "${E}" \
        || { echo "ERROR: sites were skipped for having no allele frequency:"; cat "${E}"; exit 1; }
}

# Summarises RG lines: sample, analysis, denominator, counts and lengths by class
summarise () {
    local F=$1 S=$2 A=$3 D=$4
    ### grep exits 1 when an individual has no runs at all, which is a valid
    ### result, so its status is ignored here.
    { grep "^RG" "${F}" || true; } | awk -v s="${S}" -v a="${A}" -v d="${D}" -v q="${MINQUAL}" \
        -v c1="${CLASS1}" -v c2="${CLASS2}" -v c3="${CLASS3}" '
        $2 == s && $8 >= q {
            L = $6; n++; tot += L
            if (L >= c1 && L < c2) { n1++; l1 += L }
            else if (L >= c2 && L < c3) { n2++; l2 += L }
            else if (L >= c3) { n3++; l3 += L }
        }
        END { ng = n1 + n2 + n3; lg = l1 + l2 + l3
              printf "%s\t%s\t%d\t%d\t%d\t%.6f\t%d\t%d\t%.6f\t%d\t%d\t%d\t%d\t%d\t%d\n",
                     s, a, d, n+0, tot+0, (d ? tot/d : 0), ng+0, lg+0, (d ? lg/d : 0),
                     n1+0, n2+0, n3+0, l1+0, l2+0, l3+0 }'
}

### ANSI-C quoting, so the field separators are real tabs rather than the
### two characters backslash and t.
HEADER=$'sample\tanalysis\tdenominator\tn_runs\ttotal_roh\tF_roh\tn_runs_ge100kb\troh_ge100kb\tF_roh_ge100kb\tn_c1\tn_c2\tn_c3\tlen_c1\tlen_c2\tlen_c3'

# This individual's callable intervals, concatenated in chromosome order.
# The name ends in.bed so bcftools reads them as 0-based and half-open.
build_mask () {
    local S=$1 OUT=$2 C B
    : > "${OUT}"
    while read -r C _; do
        B="${BEDDIR}/${S}.${C}.bed"
        [[ -f "${B}" ]] || { echo "ERROR: missing ${B}"; exit 1; }
        awk -v s="$(awk -v c="${C}" '$1 == c {print $2}' "${WORK}/autosomes.tsv")" \
            '$1 != s {print "ERROR: " FILENAME " holds " $1 ", expected " s > "/dev/stderr"; exit 1} {print}' "${B}" >> "${OUT}"
    done < "${WORK}/autosomes.tsv"
}

# ============================================================
# MODE=naive: every sample in one pass over the call set
# ============================================================

if [[ "${MODE}" == "naive" ]]; then
    echo "running bcftools roh on all ${NKEEP} samples, one pass"
    bcftools roh --estimate-AF "${KEEP}" -O r -o "${WORK}/naive.txt" "${VCF}" 2> "${WORK}/e.roh" \
        || { echo "ERROR: bcftools roh failed:"; cat "${WORK}/e.roh"; exit 1; }
    grep -vE '^(Number of |The --AF-tag|Estimating |Reading |Writing |[0-9]+ .*(sites|samples))' "${WORK}/e.roh" > "${WORK}/e.other" || true
    [[ -s "${WORK}/e.other" ]] && { echo "ERROR: bcftools roh reported:"; cat "${WORK}/e.other"; exit 1; }
    check_af "${WORK}/e.roh"
    [[ -s "${WORK}/naive.txt" ]] || { echo "ERROR: no output"; exit 1; }
    NRG=$(grep -c "^RG" "${WORK}/naive.txt" || true)
    NS=$(awk '$1 == "RG" {print $2}' "${WORK}/naive.txt" | sort -u | wc -l)
    echo "RG lines: ${NRG}, samples with runs: ${NS} of ${NKEEP}"
    [[ "${NRG}" -gt 0 ]] || { echo "ERROR: no runs found for any sample"; exit 1; }
    printf "%s\n" "${HEADER}" > "${WORK}/naive_summary.tsv"
    while read -r S; do summarise "${WORK}/naive.txt" "${S}" naive "${AUTOLEN}" >> "${WORK}/naive_summary.tsv"; done < "${KEEP}"
    [[ $(( $(wc -l < "${WORK}/naive_summary.tsv") - 1 )) -eq "${NKEEP}" ]] || { echo "ERROR: summary rows do not match the keep list"; exit 1; }
    mv "${WORK}/naive.txt" "${OUTDIR}/naive.txt"
    mv "${WORK}/naive_summary.tsv" "${OUTDIR}/naive_summary.tsv"
    ### Strict mode off for the report: head closing a pipe early is harmless
    ### here but would stop the script under pipefail.
    set +eu +o pipefail
    echo
    column -t "${OUTDIR}/naive_summary.tsv" | head -6
    echo "Wrote ${OUTDIR}/naive.txt and ${OUTDIR}/naive_summary.tsv"
    echo "Finished: $(date)"
    exit 0
fi

# ============================================================
# MODE=resummarise: rebuild every summary from the bcftools output already
# written. Used when only the summary definitions change, so the HMM does
# not have to run again. The masked denominators are recomputed from each
# individual's callable intervals, not read back from an existing summary.
# ============================================================

if [[ "${MODE}" == "resummarise" ]]; then
    [[ -s "${OUTDIR}/naive.txt" ]] || { echo "ERROR: missing ${OUTDIR}/naive.txt"; exit 1; }
    printf "%s\n" "${HEADER}" > "${WORK}/naive_summary.tsv"
    while read -r S; do summarise "${OUTDIR}/naive.txt" "${S}" naive "${AUTOLEN}" >> "${WORK}/naive_summary.tsv"; done < "${KEEP}"
    [[ $(( $(wc -l < "${WORK}/naive_summary.tsv") - 1 )) -eq "${NKEEP}" ]] || { echo "ERROR: naive summary rows do not match the keep list"; exit 1; }

    N=0
    while read -r S; do
        F="${OUTDIR}/${S}.masked.txt"
        [[ -s "${F}" ]] || { echo "ERROR: missing ${F}"; exit 1; }
        build_mask "${S}" "${WORK}/mask.bed"
        CALLABLE=$(awk '{s += $3 - $2} END {print s + 0}' "${WORK}/mask.bed")
        [[ "${CALLABLE}" -ge "${MIN_CALLABLE}" ]] || { echo "ERROR: only ${CALLABLE} bp callable for ${S}"; exit 1; }
        printf "%s\n" "${HEADER}" > "${WORK}/${S}.masked_summary.tsv"
        summarise "${F}" "${S}" masked "${CALLABLE}" >> "${WORK}/${S}.masked_summary.tsv"
        N=$((N + 1))
    done < "${KEEP}"
    [[ "${N}" -eq "${NKEEP}" ]] || { echo "ERROR: ${N} of ${NKEEP} individuals resummarised"; exit 1; }

    mv "${WORK}/naive_summary.tsv" "${OUTDIR}/naive_summary.tsv"
    while read -r S; do mv "${WORK}/${S}.masked_summary.tsv" "${OUTDIR}/${S}.masked_summary.tsv"; done < "${KEEP}"
    echo "resummarised ${NKEEP} individuals from existing bcftools output"
    echo "Finished: $(date)"
    exit 0
fi

# ============================================================
# MODE=combine: one summary table from the naive and masked runs
# ============================================================

if [[ "${MODE}" == "combine" ]]; then
    [[ -s "${OUTDIR}/naive_summary.tsv" ]] || { echo "ERROR: missing ${OUTDIR}/naive_summary.tsv; run MODE=naive first"; exit 1; }
    printf "%s\n" "${HEADER}" > "${WORK}/roh_summary.tsv"
    awk 'NR > 1' "${OUTDIR}/naive_summary.tsv" >> "${WORK}/roh_summary.tsv"
    while read -r S; do
        F="${OUTDIR}/${S}.masked_summary.tsv"
        [[ -s "${F}" ]] || { echo "ERROR: missing ${F}; has every masked task finished?"; exit 1; }
        awk 'NR > 1' "${F}" >> "${WORK}/roh_summary.tsv"
    done < "${KEEP}"
    NROW=$(( $(wc -l < "${WORK}/roh_summary.tsv") - 1 ))
    [[ "${NROW}" -eq $((NKEEP * 2)) ]] || { echo "ERROR: ${NROW} rows, expected $((NKEEP * 2))"; exit 1; }
    mv "${WORK}/roh_summary.tsv" "${OUTDIR}/roh_summary.tsv"
    set +eu +o pipefail
    echo
    awk -F'\t' 'NR > 1 {n[$2]++; f[$2] += $6; if (n[$2] == 1 || $6 > mx[$2]) mx[$2] = $6}
         END {for (a in n) printf "%-7s individuals %d; mean F_ROH %.4f; highest %.4f\n", a, n[a], f[a]/n[a], mx[a]}' "${OUTDIR}/roh_summary.tsv"
    echo "Wrote ${OUTDIR}/roh_summary.tsv"
    echo "Finished: $(date)"
    exit 0
fi

[[ "${MODE}" == "masked" ]] || { echo "ERROR: MODE must be naive, masked, combine, or resummarise"; exit 1; }

# ============================================================
# MODE=masked: one individual, restricted to its callable intervals
# ============================================================

if [[ -z "${SAMPLE:-}" ]]; then
    TASK="${SLURM_ARRAY_TASK_ID:?ERROR: no SLURM_ARRAY_TASK_ID and no SAMPLE}"
    SAMPLE=$(sed -n "${TASK}p" "${KEEP}")
    [[ -n "${SAMPLE}" ]] || { echo "ERROR: no individual number ${TASK} in ${KEEP}"; exit 1; }
fi
grep -qxF "${SAMPLE}" "${KEEP}" || { echo "ERROR: ${SAMPLE} is not in ${KEEP}"; exit 1; }
echo "sample:  ${SAMPLE}"
echo "autosomal length: ${AUTOLEN}"

MASK="${WORK}/${SAMPLE}.callable.bed"
build_mask "${SAMPLE}" "${MASK}"
CALLABLE=$(awk '{s += $3 - $2} END {print s + 0}' "${MASK}")
NINT=$(wc -l < "${MASK}")
echo "callable span: ${CALLABLE} bp in ${NINT} intervals ($(awk -v c="${CALLABLE}" -v a="${AUTOLEN}" 'BEGIN {printf "%.1f%%", 100 * c / a}') of the autosomes)"
[[ "${CALLABLE}" -ge "${MIN_CALLABLE}" ]] || { echo "ERROR: only ${CALLABLE} bp callable, which is implausible"; exit 1; }

echo "running bcftools roh, mask applied with -T"
bcftools roh -s "${SAMPLE}" --estimate-AF "${KEEP}" -T "${MASK}" -O r -o "${WORK}/masked.txt" "${VCF}" 2> "${WORK}/e.roh" \
    || { echo "ERROR: bcftools roh failed:"; cat "${WORK}/e.roh"; exit 1; }
grep -vE '^(Number of |The --AF-tag|Estimating |Reading |Writing |[0-9]+ .*(sites|samples))' "${WORK}/e.roh" > "${WORK}/e.other" || true
[[ -s "${WORK}/e.other" ]] && { echo "ERROR: bcftools roh reported:"; cat "${WORK}/e.other"; exit 1; }
check_af "${WORK}/e.roh"
[[ -s "${WORK}/masked.txt" ]] || { echo "ERROR: no output"; exit 1; }

### Zero runs is a valid result for an outbred individual, so it is
### reported rather than treated as a failure. The naive mode, which sees
### every individual at once, does stop if nobody has a run at all.
NRG=$(grep -c "^RG" "${WORK}/masked.txt" || true)
NOTHER=$(awk -v s="${SAMPLE}" '$1 == "RG" && $2 != s' "${WORK}/masked.txt" | wc -l)
echo "RG lines: ${NRG}"
[[ "${NOTHER}" -eq 0 ]] || { echo "ERROR: output holds runs for other samples"; exit 1; }

printf "%s\n" "${HEADER}" > "${WORK}/summary.tsv"
summarise "${WORK}/masked.txt" "${SAMPLE}" masked "${CALLABLE}" >> "${WORK}/summary.tsv"
### F_ROH is a fraction of the callable span; anything at or above 1 means
### the denominator and the runs disagree.
awk -F'\t' 'NR == 2 && ($6 < 0 || $6 >= 1) {exit 1}' "${WORK}/summary.tsv" || { echo "ERROR: implausible F_ROH:"; cat "${WORK}/summary.tsv"; exit 1; }

mv "${WORK}/masked.txt" "${OUTDIR}/${SAMPLE}.masked.txt"
mv "${MASK}" "${OUTDIR}/${SAMPLE}.callable.bed"
mv "${WORK}/summary.tsv" "${OUTDIR}/${SAMPLE}.masked_summary.tsv"

set +eu +o pipefail
echo
column -t "${OUTDIR}/${SAMPLE}.masked_summary.tsv"
echo "Wrote ${OUTDIR}/${SAMPLE}.{masked.txt,callable.bed,masked_summary.tsv}"
echo "Finished: $(date)"
