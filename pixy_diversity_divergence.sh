#!/usr/bin/env bash
# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize and format this script.

# ============================================================
#  pixy_diversity_divergence.sh. Nucleotide diversity, divergence, differentiation, Watterson's
# theta, and Tajima's D in windows. One array task per autosome.
# WHY PIXY: pi, dxy, Watterson's theta, and Tajima's D all need the number of
# sites at which a genotype could have been called as a denominator. Computed
# from a variants-only call set they are inflated in proportion to how much
# sequence is missing, and the inflation differs among windows and among
# groups, which is exactly when it matters. pixy takes the denominator from
# the invariant sites in the call set (Korunes and Samuk 2021).
# READS genotype_and_site_filters.sh, NOT THE RAW CALL SET. This is the change that matters most. The
# old pixy_diversity_divergence.sh read the raw 311-sample file, so its genotypes had never been masked
# for depth or genotype quality, its invariant denominators counted sites no
# Quino individual could be called at, and its ALT lists described all of
# E. editha. Everything here rests on the same masked genotypes as every
# other  analysis.
# PIXY 2.2.4 OR NEWER IS REQUIRED. In 2.2.3 the no_snps column of the FST
# output counts something other than SNPs per window: on a 25 Mb scaffold
# holding 565,833 SNPs it summed to 3,252,407, and a 20 kb window with 43
# SNPs was reported as 902. The author fixed this in 2.2.4. The script stops
# if it finds an older version. Nothing downstream uses no_snps in any case;
# pixy_genomewide_summaries.py works from the component columns.
# FST is Weir and Cockerham, as in previous work on this subspecies. The
# --fst_components and --tajima_components options write the per-window
# numerators and denominators, so pixy_genomewide_summaries.py can sum components across windows
# rather than averaging window estimates, which is biased when windows differ
# in callable sites, as they do here. The component columns are identified by
# name, not by position: a probe run of 2.2.4 confirmed that FST components
# sit in columns 8 to 10 as wc_fst_a, wc_fst_b, and wc_fst_c, but nothing
# depends on that staying true.
# TWO WINDOW SIZES. The smaller resolves the genomic distribution of
# differentiation; the larger carries more callable sites per window and so
# gives less noisy per-window diversity and Tajima's D, and matches the
# window used previously for Hetaerina americana.
# FOUR GROUPINGS, from population_group_files.sh:
#   elevation   localities at or above 1,100 m against the rest, 13 against 46
#   county      Riverside against San Diego, across the 75 km sampling gap
#   locality    per-locality diversity, for the regression of pi on elevation
#   elev_equal  the elevation comparison at 13 against 13, several replicates,
#               because Tajima's D depends on how many sequences were sampled
#               and the full comparison is 13 against 46. These runs compute
#               only the within-population statistics, since that is what the
#               sample size affects.
# FAILURE. pixy can exit zero having written nothing, so every run is checked
# for its expected files, for a non-empty body, and for the component columns
# pixy_genomewide_summaries.py needs. Output goes to a temporary directory and is moved into place
# only after those checks pass, so a failed task cannot leave a partial table
# where a good one was.
# (MASKED, POPDIR, OUTDIR, CHROMS, CHRNAME, WINDOWS, NCORES, PIXY_ENV,
# POPSETS) so the same script runs on small inputs.
# OUTPUTS
#   outputs/pixy/<grouping>_<window>kb/<chr>_{pi,dxy,fst,watterson_theta,tajima_d}.txt
# ============================================================

### bcftools is needed to list the samples in the call set, so that the
### population files can be checked against it. module purge removes it, and
### an earlier draft then skipped that check silently.

set -euo pipefail
BASE="${BASE:-..}"   # project root; override with BASE=/path
CHROMS="${CHROMS:-${BASE}/all_sites/chromosomes.txt}"
MASKED="${MASKED:-${BASE}/outputs/masked}"
POPDIR="${POPDIR:-${BASE}/outputs/pops}"
OUTDIR="${OUTDIR:-${BASE}/outputs/pixy}"
PIXY_ENV="${PIXY_ENV:-my_pixy_2.2.4}"

WINDOWS="${WINDOWS:-10000 20000}"
NCORES="${NCORES:-${SLURM_CPUS_PER_TASK:-8}}"
### Not named GROUPS: that is a bash built-in holding the user's numeric
### group IDs, and assigning to it silently does nothing, which made an
### earlier draft look for a population file called pop_1386.txt.
POPSETS="${POPSETS:-elevation county locality}"
### The equal-sample-size replicates are added by a glob rather than being
### named in POPSETS, because there are five of them and the count can change.
### It has to be overridable: without that, running one new grouping would also
### re-run all five replicates and overwrite results that are already final.
### ${VAR-default} rather than ${VAR:-default}, so an empty value means none.
### Extra group files to run alongside the named sets. The default picks up the
### five equal-size elevation replicates. The twenty equal-size Riverside Low
### subsamples that Tajima's D is reported from were run by pointing this at
### inputs/rivlow_subsamples/pop_rivlow_sub*.txt, which ship with this code
### because they were drawn interactively and no seed was recorded.
EXTRA_POPGLOB="${EXTRA_POPGLOB-${POPDIR}/pop_elev_equal_rep*.txt}"
STATS="pi dxy fst watterson_theta tajima_d"
MIN_PIXY="2.2.4"

echo "Started: $(date)"
echo "Host:    $(hostname)"

### conda's shell functions are unavailable in a non-interactive shell
### unless the hook is sourced explicitly
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${PIXY_ENV}"

command -v pixy  > /dev/null 2>&1 || { echo "ERROR: pixy not on PATH in ${PIXY_ENV}"; exit 1; }
command -v tabix > /dev/null 2>&1 || { echo "ERROR: tabix not on PATH; pixy needs it"; exit 1; }

PIXY_VERSION=$(pixy --version 2>&1 | grep -oE '[0-9]+\.[0-9]+\.[0-9]+' | head -1)
[[ -n "${PIXY_VERSION}" ]] || { echo "ERROR: could not read the pixy version"; exit 1; }
### Sort the two versions and require that the minimum is the smaller one.
if [[ "$(printf '%s\n%s\n' "${MIN_PIXY}" "${PIXY_VERSION}" | sort -V | head -1)" != "${MIN_PIXY}" ]]; then
    echo "ERROR: pixy ${PIXY_VERSION} is older than ${MIN_PIXY}, which fixes the no_snps bug"; exit 1
fi
echo "pixy:    ${PIXY_VERSION} (${PIXY_ENV})"

[[ -s "${CHROMS}" ]] || { echo "ERROR: missing ${CHROMS}"; exit 1; }
[[ -d "${POPDIR}" ]] || { echo "ERROR: missing ${POPDIR}; run population_group_files.sh first"; exit 1; }

mkdir -p "${OUTDIR}"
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

VCF="${MASKED}/${CHRNAME}.quino_masked.vcf.gz"
[[ -s "${VCF}" && -s "${VCF}.tbi" ]] || { echo "ERROR: missing ${VCF} or its index; has genotype_and_site_filters.sh finished?"; exit 1; }
echo "autosome: ${CHRNAME} (${SCAF})"

### Every individual named in a population file must be in the call set.
### pixy reports a missing individual only as a failure deep in its own run,
### so this gives the clearer message and stops before any work is done.
command -v bcftools > /dev/null 2>&1 || { echo "ERROR: bcftools not on PATH; it is needed to check population membership"; exit 1; }
bcftools query -l "${VCF}" | sort > "${WORK}/insample.txt"
for F in "${POPDIR}"/pop_*.txt; do
    N=$( { comm -23 <(cut -f1 "${F}" | sort -u) "${WORK}/insample.txt" || true; } | wc -l)
    [[ "${N}" -eq 0 ]] || {
        echo "ERROR: $(basename "${F}") names ${N} individuals absent from ${VCF}:"
        comm -23 <(cut -f1 "${F}" | sort -u) "${WORK}/insample.txt" | head -5
        exit 1; }
done

# Columns pixy_genomewide_summaries.py needs, per statistic
### The columns pixy_genomewide_summaries.py sums, per statistic. pixy's own --help calls the
### Tajima component column tajima_d_s_counts, but 2.2.4 writes
### tajima_d_components, so the name is checked here rather than trusted.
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
             --vcf "${VCF}" \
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
