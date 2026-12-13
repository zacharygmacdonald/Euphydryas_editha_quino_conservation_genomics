#!/usr/bin/env bash
# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# runs_of_homozygosity.sh. Calls runs of homozygosity with bcftools roh from
# the filtered SNP set, once over the whole autosomes for all individuals
# (naive) and once per individual within its callable intervals (masked), and
# summarizes run counts, lengths by class, and F_ROH for each.
#
# Inputs:  $VCF (the filtered SNP set), $KEEP (default
#          <repo>/inputs/sample_list_quino.txt),
#          $OUT_DIR/callable/bed/<sample>.<chr>.bed (from
#          callable_sites_and_heterozygosity.sh), <repo>/inputs/chromosomes.txt,
#          ${REFERENCE}.fai (autosome lengths)
# Outputs: under $OUT_DIR/$ROH_RUN (ROH_RUN defaults to roh):
#          naive.txt (bcftools roh output, all samples), naive_summary.tsv,
#          <sample>.masked.txt (bcftools roh output, one sample),
#          <sample>.callable.bed (the concatenated mask),
#          <sample>.masked_summary.tsv, roh_summary.tsv (one row per sample
#          and analysis)
# Usage:   bash runs_of_homozygosity.sh [naive | masked | <sample> | combine | resummarize]
#          With no argument, the naive analysis, then the masked analysis for
#          every individual in the keep list in turn, stopping at the first
#          failure, then combine. naive, combine, and resummarize run that
#          step only; masked runs the masked analysis for every individual;
#          a sample name runs the masked analysis for that individual.
#
# BCFtools/RoH rather than PLINK. It is a hidden Markov model rather than a
# sliding window, so it accommodates variable marker density and missing data
# without the window size, threshold, and gap parameters PLINK requires, all
# of which materially change the answer (Silva et al. 2024).
#
# Genotype likelihoods by default, as bcftools roh reads them (PL). These are
# the runs the paper reports. genotype_and_site_filters.sh sets a masked
# genotype to ./. but leaves its PL values in place, so masked genotypes still
# contribute likelihoods. GT_ONLY=1 adds -G30, which makes bcftools roh use the
# genotype calls alone, assuming a phred-scaled likelihood of 30 for the
# genotypes not called, so a missing genotype contributes nothing. That
# version is reported as a sensitivity analysis.
#
# Two analyses per individual, differing in which sites the HMM sees and in
# the denominator of F_ROH:
#   naive   run on the whole variant call set, with F_ROH computed against
#           the total length of the analyzed autosomes.
#   masked  run only within that individual's callable intervals, with
#           F_ROH computed against that individual's callable span.
# These are two denominators rather than upper and lower bounds: because
# genotype_and_site_filters.sh sets every uncallable genotype to missing, both
# analyses see almost the same informative markers. The combine step prints the
# summed run length of the two analyses and the ratio of their F_ROH values,
# beside the ratio of autosome length to callable span, so that this can be
# checked on each run.
#
# Which denominator. The callable span is reported first: F_ROH was defined
# against the autosomal length actually surveyed (McQuillan et al. 2008), and
# runs cannot be found in sequence that was never genotyped. The
# autosome-length version is kept beside it because much of the literature
# uses assembly length, and because it is one common yardstick for every
# individual, whereas callable span varies between individuals with
# sequencing depth. runs_of_homozygosity_per_individual.py tests whether
# F_ROH tracks depth.
#
# Run length is the physical length of the segment, gaps included, since
# autozygosity is a property of the segment. Counting only callable base pairs
# inside a run would not be comparable with published F_ROH values.
#
# F_ROH is also reported for runs of at least 100 kb. Short runs reflect
# background linkage disequilibrium rather than recent common ancestry, and
# their detection is the most sensitive to marker density, so most studies
# apply a minimum length. Both totals are given.
#
# Run quality. Only runs with phred-scaled quality of at least MINQUAL (30)
# are counted, here and in every script that reads the runs.
#
# Four steps, because the two analyses cost very different amounts.
#   naive        bcftools roh processes every sample in a single pass, so
#                the call set is read once.
#   masked       one run per individual, since each mask differs.
#   combine      after the other two, writing the summary table.
#   resummarize  rebuilds every summary from the bcftools output already
#                written, without rerunning the HMM.
#
# The mask is applied with -T, not -R. The callable intervals are
# genotype-level and highly fragmented, so each individual has millions of
# them. -R seeks to each interval through the index, which at that count is
# far slower than one streaming pass with -T. bcftools reads a file whose
# name ends in .bed as 0-based and half-open, which is how
# callable_sites_and_heterozygosity.sh writes them, so the concatenated mask
# keeps the .bed suffix.
#
# Allele frequencies are estimated from all individuals in the keep list,
# which is passed to --estimate-AF by name. Passing "-" (all samples) together
# with "-s <one individual>" makes bcftools estimate from that one sample
# only, so the script checks the bcftools log for the number of samples used
# and for sites skipped for want of a frequency, and stops if either is wrong.
# Estimating frequencies from the sample is mildly circular; external
# frequencies do not exist for this subspecies. In the masked analysis the
# estimate uses only the sites inside that individual's mask.
#
# Failure. bcftools stderr is captured, since bcftools 1.22 can report a read
# error and exit 0. Outputs are written to a temporary directory and moved
# into place only after all checks pass.
#
# Settings can be overridden from the environment: DATA_DIR, OUT_DIR, VCF,
# REFERENCE, KEEP, ROH_RUN, MIN_CALLABLE, MINQUAL, and GT_ONLY. ROH_RUN names
# the output folder, so that the GT_ONLY=1 sensitivity analysis can be written
# beside the main runs rather than over them.


set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DATA_DIR="${DATA_DIR:-${REPO}/data}"
OUT_DIR="${OUT_DIR:-${REPO}/results}"
VCF="${VCF:-${DATA_DIR}/quino_snps_filtered.vcf.gz}"
REFERENCE="${REFERENCE:-${DATA_DIR}/reference/ilEupEdit1.0.hap1.fna}"
KEEP="${KEEP:-${REPO}/inputs/sample_list_quino.txt}"
ROH_RUN="${ROH_RUN:-roh}"
BEDDIR="${OUT_DIR}/callable/bed"
CHROMS="${REPO}/inputs/chromosomes.txt"
FAI="${REFERENCE}.fai"
OUTDIR="${OUT_DIR}/${ROH_RUN}"
### The argument: naive, masked (every individual), combine, resummarize, a
### sample name (the masked analysis for that individual), or nothing for
### naive, masked, and combine in turn
ARG="${1:-}"
case "${ARG}" in
    "")                                  MODE=all ;;
    naive|combine|resummarize)           MODE="${ARG}" ;;
    masked)                              MODE=masked_all ;;
    *)                                   MODE=masked; SAMPLE="${ARG}" ;;
esac

### Minimum phred-scaled quality for a run to be retained.
MINQUAL="${MINQUAL:-30}"

### 0 (default): genotype likelihoods. 1: genotype calls only (-G30), the
### sensitivity analysis.
GT_ONLY="${GT_ONLY:-0}"
case "${GT_ONLY}" in
    0) ROH_OPTS=() ;;
    1) ROH_OPTS=(-G30) ;;
    *) echo "ERROR: GT_ONLY must be 0 or 1"; exit 1 ;;
esac

### Length classes. Long runs reflect recent common ancestry and short runs
### accumulate over many generations, so the distribution distinguishes a
### recent founding event from sustained small population size.
CLASS1=100000     # 100 kb
CLASS2=500000     # 500 kb
CLASS3=1000000    # 1 Mb

MIN_CALLABLE="${MIN_CALLABLE:-10000000}"

echo "Started: $(date)"
echo "mode:    ${MODE}"
echo "GT_ONLY: ${GT_ONLY}"

command -v bcftools > /dev/null 2>&1 || { echo "ERROR: bcftools not on PATH"; exit 1; }
for F in "${VCF}" "${KEEP}" "${CHROMS}" "${FAI}"; do
    [[ -s "$F" ]] || { echo "ERROR: missing $F"; exit 1; }
done
[[ -d "${BEDDIR}" ]] || { echo "ERROR: missing ${BEDDIR}"; exit 1; }
NKEEP=$(wc -l < "${KEEP}")

### No argument, or masked: each step or individual in turn. set -e stops at
### the first failure, before anything that depends on it.
if [[ "${MODE}" == "all" || "${MODE}" == "masked_all" ]]; then
    [[ "${MODE}" == "all" ]] && bash "${BASH_SOURCE[0]}" naive
    while read -r S; do
        bash "${BASH_SOURCE[0]}" "${S}" < /dev/null
    done < "${KEEP}"
    [[ "${MODE}" == "all" ]] && bash "${BASH_SOURCE[0]}" combine
    exit 0
fi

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

# Summarizes RG lines: sample, analysis, denominator, counts and lengths by class
summarize () {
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
# The name ends in .bed so bcftools reads them as 0-based and half-open.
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

# naive: every sample in one pass over the call set

if [[ "${MODE}" == "naive" ]]; then
    echo "running bcftools roh on all ${NKEEP} samples, one pass"
    bcftools roh ${ROH_OPTS[@]+"${ROH_OPTS[@]}"} --estimate-AF "${KEEP}" -O r -o "${WORK}/naive.txt" "${VCF}" 2> "${WORK}/e.roh" \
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
    while read -r S; do summarize "${WORK}/naive.txt" "${S}" naive "${AUTOLEN}" >> "${WORK}/naive_summary.tsv"; done < "${KEEP}"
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

# resummarize: rebuild every summary from the bcftools output already
# written, without running the HMM again. The masked denominators are
# recomputed from each individual's callable intervals, not read back from an
# existing summary.

if [[ "${MODE}" == "resummarize" ]]; then
    [[ -s "${OUTDIR}/naive.txt" ]] || { echo "ERROR: missing ${OUTDIR}/naive.txt"; exit 1; }
    printf "%s\n" "${HEADER}" > "${WORK}/naive_summary.tsv"
    while read -r S; do summarize "${OUTDIR}/naive.txt" "${S}" naive "${AUTOLEN}" >> "${WORK}/naive_summary.tsv"; done < "${KEEP}"
    [[ $(( $(wc -l < "${WORK}/naive_summary.tsv") - 1 )) -eq "${NKEEP}" ]] || { echo "ERROR: naive summary rows do not match the keep list"; exit 1; }

    N=0
    while read -r S; do
        F="${OUTDIR}/${S}.masked.txt"
        [[ -s "${F}" ]] || { echo "ERROR: missing ${F}"; exit 1; }
        build_mask "${S}" "${WORK}/mask.bed"
        CALLABLE=$(awk '{s += $3 - $2} END {print s + 0}' "${WORK}/mask.bed")
        [[ "${CALLABLE}" -ge "${MIN_CALLABLE}" ]] || { echo "ERROR: only ${CALLABLE} bp callable for ${S}"; exit 1; }
        printf "%s\n" "${HEADER}" > "${WORK}/${S}.masked_summary.tsv"
        summarize "${F}" "${S}" masked "${CALLABLE}" >> "${WORK}/${S}.masked_summary.tsv"
        N=$((N + 1))
    done < "${KEEP}"
    [[ "${N}" -eq "${NKEEP}" ]] || { echo "ERROR: ${N} of ${NKEEP} individuals resummarized"; exit 1; }

    mv "${WORK}/naive_summary.tsv" "${OUTDIR}/naive_summary.tsv"
    while read -r S; do mv "${WORK}/${S}.masked_summary.tsv" "${OUTDIR}/${S}.masked_summary.tsv"; done < "${KEEP}"
    echo "resummarized ${NKEEP} individuals from existing bcftools output"
    echo "Finished: $(date)"
    exit 0
fi

# combine: one summary table from the naive and masked runs

if [[ "${MODE}" == "combine" ]]; then
    [[ -s "${OUTDIR}/naive_summary.tsv" ]] || { echo "ERROR: missing ${OUTDIR}/naive_summary.tsv; run the naive step first"; exit 1; }
    printf "%s\n" "${HEADER}" > "${WORK}/roh_summary.tsv"
    awk 'NR > 1' "${OUTDIR}/naive_summary.tsv" >> "${WORK}/roh_summary.tsv"
    while read -r S; do
        F="${OUTDIR}/${S}.masked_summary.tsv"
        [[ -s "${F}" ]] || { echo "ERROR: missing ${F}; has every masked run finished?"; exit 1; }
        awk 'NR > 1' "${F}" >> "${WORK}/roh_summary.tsv"
    done < "${KEEP}"
    NROW=$(( $(wc -l < "${WORK}/roh_summary.tsv") - 1 ))
    [[ "${NROW}" -eq $((NKEEP * 2)) ]] || { echo "ERROR: ${NROW} rows, expected $((NKEEP * 2))"; exit 1; }
    mv "${WORK}/roh_summary.tsv" "${OUTDIR}/roh_summary.tsv"
    set +eu +o pipefail
    echo
    awk -F'\t' 'NR > 1 {n[$2]++; f[$2] += $6; if (n[$2] == 1 || $6 > mx[$2]) mx[$2] = $6}
         END {for (a in n) printf "%-7s individuals %d; mean F_ROH %.4f; highest %.4f\n", a, n[a], f[a]/n[a], mx[a]}' "${OUTDIR}/roh_summary.tsv"
    ### The two analyses compared: summed run length, the ratio of masked to
    ### naive F_ROH, and the ratio of autosome length to callable span, which
    ### the F_ROH ratio equals if both analyses find the same runs.
    awk -F'\t' 'NR > 1 {L[$1, $2] = $5; F[$1, $2] = $6; D[$1, $2] = $3; s[$1]}
         END {for (i in s) { n++; tn += L[i, "naive"]; tm += L[i, "masked"]
                 if (F[i, "naive"] > 0) { k++; rf += F[i, "masked"] / F[i, "naive"] }
                 rd += D[i, "naive"] / D[i, "masked"] }
              printf "summed run length, masked against naive: %+.2f%%\n", 100 * (tm - tn) / tn
              printf "mean ratio of masked to naive F_ROH: %.3f (over %d individuals with naive runs)\n", rf / k, k
              printf "mean ratio of autosome length to callable span: %.3f\n", rd / n }' "${OUTDIR}/roh_summary.tsv"
    echo "Wrote ${OUTDIR}/roh_summary.tsv"
    echo "Finished: $(date)"
    exit 0
fi

# masked: one individual, restricted to its callable intervals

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
bcftools roh ${ROH_OPTS[@]+"${ROH_OPTS[@]}"} -s "${SAMPLE}" --estimate-AF "${KEEP}" -T "${MASK}" -O r -o "${WORK}/masked.txt" "${VCF}" 2> "${WORK}/e.roh" \
    || { echo "ERROR: bcftools roh failed:"; cat "${WORK}/e.roh"; exit 1; }
grep -vE '^(Number of |The --AF-tag|Estimating |Reading |Writing |[0-9]+ .*(sites|samples))' "${WORK}/e.roh" > "${WORK}/e.other" || true
[[ -s "${WORK}/e.other" ]] && { echo "ERROR: bcftools roh reported:"; cat "${WORK}/e.other"; exit 1; }
check_af "${WORK}/e.roh"
[[ -s "${WORK}/masked.txt" ]] || { echo "ERROR: no output"; exit 1; }

### Zero runs is a valid result for an outbred individual, so it is
### reported rather than treated as a failure. The naive step, which sees
### every individual at once, does stop if nobody has a run at all.
NRG=$(grep -c "^RG" "${WORK}/masked.txt" || true)
NOTHER=$(awk -v s="${SAMPLE}" '$1 == "RG" && $2 != s' "${WORK}/masked.txt" | wc -l)
echo "RG lines: ${NRG}"
[[ "${NOTHER}" -eq 0 ]] || { echo "ERROR: output holds runs for other samples"; exit 1; }

printf "%s\n" "${HEADER}" > "${WORK}/summary.tsv"
summarize "${WORK}/masked.txt" "${SAMPLE}" masked "${CALLABLE}" >> "${WORK}/summary.tsv"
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
