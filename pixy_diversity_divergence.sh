#!/usr/bin/env bash
# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# pixy_diversity_divergence.sh. Computes nucleotide diversity, divergence,
# differentiation (Weir and Cockerham FST), Watterson's theta, and Tajima's D
# in windows with pixy, from the masked all-sites call set, for each
# population grouping and window size, one autosome at a time.
#
# Inputs:  $OUT_DIR/masked/<chr>.quino_masked.vcf.gz (+.tbi, from
#          genotype_and_site_filters.sh), <repo>/inputs/pop_<grouping>.txt
#          (supplied in the repository; population_group_files.sh regenerates
#          them under $OUT_DIR/pops), <repo>/inputs/chromosomes.txt
# Outputs: $OUT_DIR/pixy/<grouping>_<window>kb/<chr>_{pi,dxy,fst,watterson_theta,tajima_d}.txt,
#          $OUT_DIR/pixy/<grouping>_<window>kb/<chr>.pixy.log
# Usage:   bash pixy_diversity_divergence.sh [chromosome]
#          With no argument, every autosome in inputs/chromosomes.txt is run
#          in turn (chrZ skipped), stopping at the first failure.
#
# pixy is used because pi, dxy, Watterson's theta, and Tajima's D all need
# the number of sites at which a genotype could have been called as a
# denominator. Computed from a variants-only call set they are inflated in
# proportion to how much sequence is missing, and the inflation differs among
# windows and among groups. pixy takes the denominator from the invariant
# sites in the call set (Korunes and Samuk 2021).
#
# The input is the masked call set from genotype_and_site_filters.sh, so pixy
# rests on the same masked genotypes as every other analysis, its invariant
# denominators count only sites a Quino individual could be called at, and
# its ALT lists describe Quino alone.
#
# pixy 2.2.4 or newer is required. In 2.2.3 the no_snps column of the FST
# output counts something other than SNPs per window. The script stops if it
# finds an older version. pixy_genomewide_summaries.py works from the
# component columns; divergence_along_genome_figure.R uses no_snps to set a
# minimum number of SNPs per FST window.
# pixy is taken from the conda environment named in PIXY_ENV (default pixy);
# set PIXY_ENV empty to use the pixy already on PATH without activating an
# environment.
#
# FST is Weir and Cockerham, as in previous work on this subspecies. The
# --fst_components and --tajima_components options write the per-window
# numerators and denominators, so pixy_genomewide_summaries.py can sum
# components across windows instead of averaging window estimates, which is
# biased when windows differ in callable sites, as they do here. The component
# columns are identified by name, not by position.
#
# Two window sizes. The smaller resolves the genomic distribution of
# differentiation; the larger carries more callable sites per window and so
# gives less noisy per-window diversity and Tajima's D.
#
# Five groupings, as defined in population_group_files.sh:
#   elevation       localities at or above 1,100 m against the rest, 13 against 46
#   county          Riverside against San Diego, across the 75 km sampling gap
#   riverside_elev  the elevation contrast within Riverside, 13 against 17
#   locality        per-locality diversity, for the regression of pi on elevation
#   elev_equal      the elevation comparison at 13 against 13, five replicates,
#                   because Tajima's D depends on how many sequences were
#                   sampled. These runs compute only the within-population
#                   statistics, since that is what the sample size affects.
# The first four are named in POPSETS; the replicates are added by EXTRA_POPGLOB.
#
# Failure. pixy can exit zero having written nothing, so every run is checked
# for its expected files, for a non-empty body, and for the component columns
# pixy_genomewide_summaries.py needs. Output goes to a temporary directory and
# is moved into place only after those checks pass.
#
# Settings can be overridden from the environment: OUT_DIR, WINDOWS, NCORES,
# PIXY_ENV, POPSETS, and EXTRA_POPGLOB.


set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT_DIR="${OUT_DIR:-${REPO}/results}"
CHROMS="${REPO}/inputs/chromosomes.txt"
MASKED="${OUT_DIR}/masked"
POPDIR="${REPO}/inputs"
OUTDIR="${OUT_DIR}/pixy"
### Empty means use the pixy already on PATH
PIXY_ENV="${PIXY_ENV-pixy}"

WINDOWS="${WINDOWS:-10000 20000}"
NCORES="${NCORES:-8}"
### Not named GROUPS: that is a bash built-in holding the numeric group IDs
### of the current process, and assigning to it does nothing.
POPSETS="${POPSETS:-elevation county riverside_elev locality}"
### Extra group files to run alongside the named sets, added by a glob because
### the number of replicates can change. The default picks up the five
### equal-size elevation replicates. Set it empty to run none (it uses
### ${VAR-default}, so an empty value is not replaced by the default). The
### twenty equal-size Riverside Low subsamples that Tajima's D is reported
### from are run by pointing this at inputs/rivlow_subsamples/pop_rivlow_sub*.txt.
### Those twenty files are the subsamples used in the paper; they are included
### in inputs/ because they were drawn without a recorded seed.
EXTRA_POPGLOB="${EXTRA_POPGLOB-${POPDIR}/pop_elev_equal_rep*.txt}"
STATS="pi dxy fst watterson_theta tajima_d"
MIN_PIXY="2.2.4"

### With no argument, every autosome in the list in turn, stopping at the
### first failure; otherwise the argument names one autosome.
if [[ $# -eq 0 ]]; then
    [[ -s "${CHROMS}" ]] || { echo "ERROR: missing ${CHROMS}"; exit 1; }
    for C in $(awk '{sub(/\r$/, "")} NF && $1 != "chrZ" {print $1}' "${CHROMS}"); do
        bash "${BASH_SOURCE[0]}" "${C}" || { echo "ERROR: ${C} failed"; exit 1; }
    done
    exit 0
fi
CHRNAME="$1"

echo "Started: $(date)"

if [[ -n "${PIXY_ENV}" ]]; then
    ### conda's shell functions are unavailable inside a script
    ### unless the hook is sourced explicitly
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate "${PIXY_ENV}"
fi

command -v pixy  > /dev/null 2>&1 || { echo "ERROR: pixy not on PATH${PIXY_ENV:+ in ${PIXY_ENV}}"; exit 1; }
command -v tabix > /dev/null 2>&1 || { echo "ERROR: tabix not on PATH; pixy needs it"; exit 1; }

PIXY_VERSION=$(pixy --version 2>&1 | grep -oE '[0-9]+\.[0-9]+\.[0-9]+' | head -1)
[[ -n "${PIXY_VERSION}" ]] || { echo "ERROR: could not read the pixy version"; exit 1; }
### Sort the two versions and require that the minimum is the smaller one.
if [[ "$(printf '%s\n%s\n' "${MIN_PIXY}" "${PIXY_VERSION}" | sort -V | head -1)" != "${MIN_PIXY}" ]]; then
    echo "ERROR: pixy ${PIXY_VERSION} is older than ${MIN_PIXY}, the first version that counts no_snps correctly"; exit 1
fi
echo "pixy:    ${PIXY_VERSION}${PIXY_ENV:+ (${PIXY_ENV})}"

[[ -s "${CHROMS}" ]] || { echo "ERROR: missing ${CHROMS}"; exit 1; }
[[ -d "${POPDIR}" ]] || { echo "ERROR: missing ${POPDIR}"; exit 1; }

mkdir -p "${OUTDIR}"
WORK=$(mktemp -d "${OUTDIR}/.work.XXXXXX")
trap 'rm -rf "${WORK}"' EXIT

awk '{sub(/\r$/, "")} NF && $1 != "chrZ" {print $1 "\t" $2}' "${CHROMS}" > "${WORK}/autosomes.tsv"
[[ "${CHRNAME}" != "chrZ" ]] || { echo "ERROR: chrZ is not genotyped"; exit 1; }
SCAF=$(awk -v c="${CHRNAME}" '$1 == c {print $2}' "${WORK}/autosomes.tsv")
[[ -n "${SCAF}" ]] || { echo "ERROR: ${CHRNAME} not in ${CHROMS}"; exit 1; }

MASKED_VCF="${MASKED}/${CHRNAME}.quino_masked.vcf.gz"
[[ -s "${MASKED_VCF}" && -s "${MASKED_VCF}.tbi" ]] || { echo "ERROR: missing ${MASKED_VCF} or its index; has genotype_and_site_filters.sh finished?"; exit 1; }
echo "autosome: ${CHRNAME} (${SCAF})"

### Every individual named in a population file must be in the call set.
### pixy reports a missing individual only as a failure deep in its own run,
### so this gives the clearer message and stops before any work is done.
command -v bcftools > /dev/null 2>&1 || { echo "ERROR: bcftools not on PATH; it is needed to check population membership"; exit 1; }
bcftools query -l "${MASKED_VCF}" | sort > "${WORK}/insample.txt"
for F in "${POPDIR}"/pop_*.txt; do
    N=$( { comm -23 <(cut -f1 "${F}" | sort -u) "${WORK}/insample.txt" || true; } | wc -l)
    [[ "${N}" -eq 0 ]] || {
        echo "ERROR: $(basename "${F}") names ${N} individuals absent from ${MASKED_VCF}:"
        comm -23 <(cut -f1 "${F}" | sort -u) "${WORK}/insample.txt" | head -5
        exit 1; }
done

### The columns pixy_genomewide_summaries.py sums, per statistic. pixy's own
### --help calls the Tajima component column tajima_d_s_counts, but 2.2.4
### writes tajima_d_components, so the name is checked here.
declare -A NEEDED=(
    [pi]="count_diffs count_comparisons"
    [dxy]="count_diffs count_comparisons"
    [fst]="wc_fst_a wc_fst_b wc_fst_c"
    [tajima_d]="raw_pi raw_watterson_theta tajima_d_stdev tajima_d_components no_sites"
)

check_table () {
    local F=$1 STAT=$2 C
    [[ -s "${F}" ]] || { echo "ERROR: ${F} is empty or missing"; return 1; }
    [[ $(wc -l < "${F}") -ge 2 ]] || { echo "ERROR: ${F} holds only a header"; return 1; }
    for C in ${NEEDED[${STAT}]:-}; do
        head -1 "${F}" | tr '\t' '\n' | grep -qxF "${C}" \
            || { echo "ERROR: ${F} has no ${C} column, which pixy_genomewide_summaries.py needs"; return 1; }
    done
    return 0
}

# ------------------------------------------------------------
# One pixy run per grouping per window size
# ------------------------------------------------------------

NRUN=0
for WINDOW in ${WINDOWS}; do
    WKB=$(( WINDOW / 1000 ))
    for POPFILE in $(for G in ${POPSETS}; do echo "${POPDIR}/pop_${G}.txt"; done) ${EXTRA_POPGLOB}; do
        [[ -s "${POPFILE}" ]] || { echo "NOTE: ${POPFILE} not found, skipping"; continue; }
        GROUP=$(basename "${POPFILE}" .txt); GROUP=${GROUP#pop_}
        NPOP=$(cut -f2 "${POPFILE}" | sort -u | wc -l)
        NIND=$(wc -l < "${POPFILE}")

        ### The equal-sample-size replicates exist for Tajima's D, which is
        ### what sample size distorts, so they skip the between-population
        ### statistics. dxy and fst need at least two populations in any case.
        RUNSTATS="${STATS}"; EXTRA="--fst_components --tajima_components"
        if [[ "${GROUP}" == elev_equal_rep* || "${NPOP}" -lt 2 ]]; then
            RUNSTATS="pi watterson_theta tajima_d"; EXTRA="--tajima_components"
        fi

        echo
        echo "=== ${GROUP}, ${WKB} kb: ${NPOP} populations, ${NIND} individuals, stats: ${RUNSTATS} ==="
        GWORK="${WORK}/${GROUP}_${WKB}kb"; mkdir -p "${GWORK}"

        pixy --stats ${RUNSTATS} \
             --vcf "${MASKED_VCF}" \
             --populations "${POPFILE}" \
             --window_size "${WINDOW}" \
             --n_cores "${NCORES}" \
             --fst_type wc \
             ${EXTRA} \
             --output_folder "${GWORK}" \
             --output_prefix "${CHRNAME}" \
             --chromosomes "${SCAF}" > "${GWORK}/pixy.log" 2>&1 \
          || { echo "ERROR: pixy failed for ${GROUP} at ${WKB} kb:"; tail -20 "${GWORK}/pixy.log"; exit 1; }

        ### pixy can exit zero having written nothing, so check every table
        for STAT in ${RUNSTATS}; do
            F="${GWORK}/${CHRNAME}_${STAT}.txt"
            check_table "${F}" "${STAT}" || { echo "  see ${GWORK}/pixy.log"; tail -20 "${GWORK}/pixy.log"; exit 1; }
            echo "  ${STAT}: $(( $(wc -l < "${F}") - 1 )) rows"
        done
        NRUN=$((NRUN + 1))
    done
done

[[ "${NRUN}" -gt 0 ]] || { echo "ERROR: no population file produced a run"; exit 1; }

# All checks passed: move each set of tables into place
for GWORK in "${WORK}"/*kb; do
    [[ -d "${GWORK}" ]] || continue
    G=$(basename "${GWORK}")
    mkdir -p "${OUTDIR}/${G}"
    for F in "${GWORK}"/${CHRNAME}_*.txt; do mv "${F}" "${OUTDIR}/${G}/"; done
    mv "${GWORK}/pixy.log" "${OUTDIR}/${G}/${CHRNAME}.pixy.log"
done

echo
echo "${NRUN} pixy runs for ${CHRNAME}, written under ${OUTDIR}"
echo "Finished: $(date)"
