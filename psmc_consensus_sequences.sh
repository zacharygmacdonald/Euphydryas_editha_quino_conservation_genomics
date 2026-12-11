#!/usr/bin/env bash
# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize and format this script.

# ============================================================
#  psmc_consensus_sequences.sh. Diploid consensus sequences for the PSMC individuals, one
# array task per autosome, all selected individuals in one pass.
# WHY THE CONSENSUS IS BUILT HERE AND NOT FROM THE RAW CALL SET. Extracting
# per-individual BCFs from the raw 311-sample call set and building the
# consensus from those goes wrong at a
# record multiallelic anywhere in E. editha (ALT such as "T,*"): such a
# consensus writes N for every heterozygote and alternative homozygote but the
# reference base for 0/0, so heterozygous sites are lost exactly where
# reference calls are kept. Heterozygosity is biased down, and PSMC reads
# missing heterozygosity as smaller population sizes.
# Here the consensus is built from the masked Quino call set (genotype_and_site_filters.sh), where
# ALT lists hold only SNP alleles carried by unmasked Quino genotypes and
# every genotype outside the individual's depth bounds or below GQ 20 is
# already missing. Nothing is re-filtered.
# CODING, per position of the autosome
#   position absent from genotype_and_site_filters.sh (dropped there, or never called)   N
#   genotype missing (./.)                                       N
#   homozygote a/a                                               that base
#   heterozygote a/b, including 0/2 and 1/2                      IUPAC code of the two bases
# Uncallable sequence is N and never the reference base: a run without
# heterozygous sites is read by PSMC as recent coalescence, so reference in
# place of N would manufacture bottlenecks.
# One pass over each autosome serves all selected individuals, so the genotype_and_site_filters.sh
# files are read once in total rather than once per individual.
# CHECKS. Each sequence must be exactly the autosome length from the.fai.
# For each individual, the callable and heterozygous counts written here
# must equal those callable_sites_and_heterozygosity.sh wrote for the same autosome, because both are counts
# of the same unmasked genotypes. bcftools stderr is captured, since
# bcftools 1.22 can report a read error and exit 0 (found in depth_bounds_per_individual.sh). Outputs go
# to a temporary directory and are moved into place only after all checks
# pass.
# SAMPLES, FAI, CHROMS, OUTDIR, CHRNAME) so the same script can be pointed at
# a subset.
# OUTPUTS
#   outputs/psmc/consensus/<sample>/<chr>.fa    per individual, per autosome
#   outputs/psmc/consensus/counts/<chr>.tsv     callable, het, and N per individual
# ============================================================


set -euo pipefail
BASE="${BASE:-..}"   # project root; override with BASE=/path
CHROMS="${CHROMS:-${BASE}/all_sites/chromosomes.txt}"
FAI="${FAI:-${BASE}/reference/ilEupEdit1.0.hap1.fna.fai}"
MASKED="${MASKED:-${BASE}/outputs/masked}"
COUNTS="${COUNTS:-${BASE}/outputs/callable/counts}"
SAMPLES="${SAMPLES:-${BASE}/outputs/psmc/psmc_samples.txt}"
OUTDIR="${OUTDIR:-${BASE}/outputs/psmc/consensus}"

echo "Started: $(date)"
echo "Host:    $(hostname)"

command -v bcftools > /dev/null 2>&1 || { echo "ERROR: bcftools not on PATH"; exit 1; }
for F in "${CHROMS}" "${FAI}" "${SAMPLES}"; do
    [[ -s "$F" ]] || { echo "ERROR: missing $F"; exit 1; }
done
NS=$(wc -l < "${SAMPLES}")
[[ $(sort -u "${SAMPLES}" | wc -l) -eq "${NS}" ]] || { echo "ERROR: duplicate names in ${SAMPLES}"; exit 1; }

mkdir -p "${OUTDIR}/counts"
WORK=$(mktemp -d "${OUTDIR}/.work.XXXXXX")
trap 'rm -rf "${WORK}"' EXIT

awk '{sub(/\r$/, "")} NF && $1 != "chrZ" {print $1 "\t" $2}' "${CHROMS}" > "${WORK}/autosomes.tsv"
if [[ -z "${CHRNAME:-}" ]]; then
    TASK="${SLURM_ARRAY_TASK_ID:?ERROR: no SLURM_ARRAY_TASK_ID and no CHRNAME}"
    CHRNAME=$(awk -v t="${TASK}" 'NR == t {print $1}' "${WORK}/autosomes.tsv")
    [[ -n "${CHRNAME}" ]] || { echo "ERROR: no autosome number ${TASK} in ${CHROMS}"; exit 1; }
fi
[[ "${CHRNAME}" != "chrZ" ]] || { echo "ERROR: chrZ is not genotyped"; exit 1; }
SCAF=$(awk -v c="${CHRNAME}" '$1 == c {print $2}' "${WORK}/autosomes.tsv")
[[ -n "${SCAF}" ]] || { echo "ERROR: ${CHRNAME} not in ${CHROMS}"; exit 1; }
LEN=$(awk -v s="${SCAF}" '$1 == s {print $2; exit}' "${FAI}")
[[ -n "${LEN}" ]] || { echo "ERROR: ${SCAF} not in ${FAI}"; exit 1; }

IN="${MASKED}/${CHRNAME}.quino_masked.vcf.gz"
CC="${COUNTS}/${CHRNAME}.callable_het.tsv"
for F in "${IN}" "${IN}.tbi" "${CC}"; do
    [[ -s "$F" ]] || { echo "ERROR: missing $F"; exit 1; }
done
echo "Autosome: ${CHRNAME} (${SCAF}, ${LEN} bp); individuals: ${NS}"

bcftools query -l "${IN}" > "${WORK}/insample.txt" 2> "${WORK}/err.list" || { cat "${WORK}/err.list"; exit 1; }
NABS=$( { grep -vxFf "${WORK}/insample.txt" "${SAMPLES}" || true; } | wc -l)
[[ "${NABS}" -eq 0 ]] || { echo "ERROR: ${NABS} selected individuals absent from ${IN}"; exit 1; }

mkdir -p "${WORK}/fa"
echo "building consensus $(date +%T)"

set +e
bcftools query -H -S "${SAMPLES}" -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' "${IN}" 2> "${WORK}/e1.query" \
| awk -F'\t' -v scaf="${SCAF}" -v len="${LEN}" -v fadir="${WORK}/fa" -v countf="${WORK}/counts.tsv" '
    function die(msg) { print "ERROR: " msg > "/dev/stderr"; failed = 1; exit 1 }
    function iupac(a, b,   s) {
        if (a == b) return a
        s = (a < b ? a b : b a)
        return code[s]
    }
    # Append one base to individual k, writing complete 60-base lines
    function put(k, ch) {
        buf[k] = buf[k] ch
        if (length(buf[k]) == 60) { print buf[k] > fa[k]; buf[k] = "" }
    }
    BEGIN {
        code["AC"] = "M"; code["AG"] = "R"; code["AT"] = "W"
        code["CG"] = "S"; code["CT"] = "Y"; code["GT"] = "K"
    }
    NR == 1 {
        for (i = 5; i <= NF; i++) {
            s = $i; sub(/^\[[0-9]+\]/, "", s); sub(/:GT$/, "", s)
            k = i - 4; name[k] = s; fa[k] = fadir "/" s ".fa"
            print ">" scaf > fa[k]; buf[k] = ""
        }
        n = NF - 4; last = 0; next
    }
    {
        if (NF != n + 4) die("record at " $2 " has " (NF - 4) " genotypes, expected " n)
        if ($1 != scaf) die("CHROM " $1 " is not " scaf)
        pos = $2 + 0
        if (pos <= last) die("position " pos " duplicated or out of order")
        if (pos > len) die("position " pos " beyond the autosome length " len)
        if ($3 !~ /^[ACGT]$/ || ($4 != "." && $4 !~ /^[ACGT](,[ACGT])*$/)) die("non-SNP record at " pos ": " $3 " " $4)
        while (last < pos - 1) { last++; for (k = 1; k <= n; k++) { put(k, "N"); nN[k]++ } }
        na = split($3 ($4 == "." ? "" : "," $4), al, ",")
        for (k = 1; k <= n; k++) {
            g = $(k + 4)
            if (g == "./." || g == ".|." || g == ".") { put(k, "N"); nN[k]++; continue }
            if (g !~ /^[0-9]+[\/|][0-9]+$/) die("unexpected genotype " g " at " pos)
            split(g, a, /[\/|]/)
            if (a[1] + 1 > na || a[2] + 1 > na) die("allele index beyond ALT list at " pos)
            b1 = al[a[1] + 1]; b2 = al[a[2] + 1]
            put(k, iupac(b1, b2)); call[k]++
            if (b1 != b2) het[k]++
        }
        last = pos
    }
    END {
        if (failed) exit 1
        while (last < len) { last++; for (k = 1; k <= n; k++) { put(k, "N"); nN[k]++ } }
        print "sample\tcallable\thet\tN\tlength" > countf
        for (k = 1; k <= n; k++) {
            if (buf[k] != "") print buf[k] > fa[k]
            close(fa[k])
            printf "%s\t%d\t%d\t%d\t%d\n", name[k], call[k], het[k], nN[k], len > countf
        }
    }' 2> "${WORK}/e2.consensus"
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
echo "built $(date +%T)"

# ------------------------------------------------------------
# Checks
# ------------------------------------------------------------

[[ $(( $(wc -l < "${WORK}/counts.tsv") - 1 )) -eq "${NS}" ]] || { echo "ERROR: counts for the wrong number of individuals"; exit 1; }

# Every sequence is exactly the autosome length, and callable + N = length
while read -r S; do
    F="${WORK}/fa/${S}.fa"
    [[ -s "${F}" ]] || { echo "ERROR: no consensus for ${S}"; exit 1; }
    L=$(awk 'NR > 1 {n += length($0)} END {print n + 0}' "${F}")
    [[ "${L}" -eq "${LEN}" ]] || { echo "ERROR: ${S} consensus is ${L} bp, expected ${LEN}"; exit 1; }
done < "${SAMPLES}"
NBAD=$(awk -F'\t' 'NR > 1 && $2 + $4 != $5' "${WORK}/counts.tsv" | wc -l)
[[ "${NBAD}" -eq 0 ]] || { echo "ERROR: callable + N differs from the length for ${NBAD} individuals"; exit 1; }

# Callable and het must equal callable_sites_and_heterozygosity.sh's counts for the same autosome
NDIFF=$(awk -F'\t' 'NR == FNR {if (FNR > 1) {c[$1] = $2; h[$1] = $3}; next}
                    FNR > 1 && (!($1 in c) || c[$1] != $2 || h[$1] != $3)' "${CC}" "${WORK}/counts.tsv" | wc -l)
if [[ "${NDIFF}" -ne 0 ]]; then
    echo "ERROR: callable or het counts differ from callable_sites_and_heterozygosity.sh for ${NDIFF} individuals:"
    awk -F'\t' 'NR == FNR {if (FNR > 1) {c[$1] = $2; h[$1] = $3}; next}
                FNR > 1 && (c[$1] != $2 || h[$1] != $3) {print "  " $1, "here", $2, $3, "callable_sites_and_heterozygosity.sh", c[$1], h[$1]}' "${CC}" "${WORK}/counts.tsv"
    exit 1
fi

# All checks passed: move into place
while read -r S; do
    mkdir -p "${OUTDIR}/${S}"
    mv "${WORK}/fa/${S}.fa" "${OUTDIR}/${S}/${CHRNAME}.fa"
done < "${SAMPLES}"
mv "${WORK}/counts.tsv" "${OUTDIR}/counts/${CHRNAME}.tsv"

set +eu +o pipefail
echo
awk -F'\t' 'NR > 1 {c += $2; h += $3; n++} END {printf "individuals %d; mean callable %.0f of %d bp; pooled het/callable %.6f\n", n, c/n, $5, (c ? h/c : 0)}' "${OUTDIR}/counts/${CHRNAME}.tsv"
echo "Wrote ${OUTDIR}/<sample>/${CHRNAME}.fa for ${NS} individuals"
echo "Wrote ${OUTDIR}/counts/${CHRNAME}.tsv"
echo "Finished: $(date)"
