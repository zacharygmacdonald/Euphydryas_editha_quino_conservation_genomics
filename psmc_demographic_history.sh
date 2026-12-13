#!/usr/bin/env bash
# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.

# ============================================================
#  psmc_demographic_history.sh. PSMC, one array task per individual: the
# individual with the most callable sequence at each of the 25 localities
# (selected in psmc_select_individuals.sh).
#
# More individuals rather than bootstraps. Bootstraps show how well a single
# genome's curve is constrained by its own data; independent genomes show
# whether the inferred history is shared, which is the question for a
# subspecies. Bootstrapping is not part of this script.
#
# PSMC resolves the deep past far better than the recent past. What it
# contributes is the long-term trajectory against which any recent event is
# read.
#
# Input. The per-autosome consensus sequences from
# psmc_consensus_sequences.sh, built from the masked Quino call set
# (genotype_and_site_filters.sh). Uncallable sequence is N, never reference,
# and heterozygotes at sites that are multiallelic elsewhere in E. editha are
# kept. The consensus is assembled in the chromosome order of
# all_sites/chromosomes.txt, chrZ excluded.
#
# fq2psmcfa bins the consensus into 100 bp blocks: a block is N if more than
# 90% of it is N, K if it holds a heterozygous (two-base IUPAC) site, and T
# otherwise. It also drops, without a message, any chromosome with fewer than
# 20% callable bases or fewer than 10,000. The number of chromosomes in the
# psmcfa is therefore counted, and any dropped chromosome is named in the log
# and in <sample>.het.tsv.
#
# On -r. -r sets the starting value of theta/rho for the EM; psmc
# re-estimates rho during optimisation. Some starting values leave every
# lambda at its initial value of 1, with QD returning -1e308 in every round,
# which means the objective function overflowed and the optimiser never
# moved. Which starting values converge depends on theta, so a range of
# values is run for every individual and each run is checked. The range
# starts from a value derived from biology: the paternal linkage map of
# Melitaea cinxia spans 1,642 cM across 318 Mb (Ahola et al. 2014; Rastas et
# al. 2013), giving 5.2 cM/Mb in males; lepidopteran females are achiasmatic
# (Suomalainen 1966), so the sex-averaged rate is 2.6e-8 per bp per
# generation, and with mu = 2.9e-9 (Keightley et al. 2015) the implied ratio
# is 0.11.
#
# A run in which lambda never moves from 1, or which overflows, is kept as
# <sample>.r<R>.psmc.unfitted and must not be plotted. The methods report the
# fitted theta/rho, taken from the last TR line, not the starting value.
#
# The interval pattern is the human default. Li and Durbin recommend checking
# that each interval holds enough recombination events; the counts are read
# from the RS lines by psmc_trajectories_and_diagnostics.py, which keeps only
# parameter blocks where every genome has at least 4,000 events.
#
# Failure. The consensus, psmcfa, and PSMC runs are written to a temporary
# directory and moved into place only when at least one starting value has
# converged, so a failed task leaves earlier output for that individual
# untouched. An existing psmcfa is never reused: it is rebuilt from the
# consensus every time.
#
# Settings can be overridden from the environment: CONSENSUS, SAMPLES,
# CHROMS, OUTDIR, SAMPLE, MIN_CALLABLE, MIN_HETBINS, PSMC_N, and R_LIST.
#
# Outputs, per individual, in outputs/psmc/
#   <sample>.consensus.fa.gz, <sample>.psmcfa, <sample>.het.tsv,
#   <sample>.r<R>.psmc (fitted) and <sample>.r<R>.psmc.unfitted
# ============================================================


set -euo pipefail
BASE="${BASE:-..}"   # project root; override with BASE=/path
SOFT="${PSMC_DIR:?set PSMC_DIR to the directory holding the psmc, fq2psmcfa and psmc_plot.pl binaries}"
CHROMS="${CHROMS:-${BASE}/all_sites/chromosomes.txt}"
CONSENSUS="${CONSENSUS:-${BASE}/outputs/psmc/consensus}"
SAMPLES="${SAMPLES:-${BASE}/outputs/psmc/psmc_samples.txt}"
OUTDIR="${OUTDIR:-${BASE}/outputs/psmc}"

MIN_CALLABLE="${MIN_CALLABLE:-10000000}"   # fewer callable sites than this means something upstream failed
MIN_HETBINS="${MIN_HETBINS:-10000}"        # heterozygous 100 bp bins; without them PSMC has nothing to fit
PSMC_N="${PSMC_N:-25}"                     # EM iterations

### From the value derived from the Melitaea map up to values high enough to
### avoid the overflow described above. Which of these fit is checked per run.
read -r -a R_VALUES <<< "${R_LIST:-0.1 0.5 1 5 10 20}"
PATTERN="4+25*2+4+6"

echo "Started: $(date)"
echo "Host:    $(hostname)"

for B in "${SOFT}/psmc" "${SOFT}/utils/fq2psmcfa"; do
    [[ -x "$B" ]] || { echo "ERROR: missing $B"; exit 1; }
done
for T in gzip; do command -v "$T" > /dev/null 2>&1 || { echo "ERROR: $T not on PATH"; exit 1; }; done
for F in "${CHROMS}" "${SAMPLES}"; do
    [[ -s "$F" ]] || { echo "ERROR: missing $F"; exit 1; }
done

if [[ -z "${SAMPLE:-}" ]]; then
    TASK="${SLURM_ARRAY_TASK_ID:?ERROR: no SLURM_ARRAY_TASK_ID and no SAMPLE}"
    SAMPLE=$(sed -n "${TASK}p" "${SAMPLES}")
    [[ -n "${SAMPLE}" ]] || { echo "ERROR: no individual number ${TASK} in ${SAMPLES}"; exit 1; }
fi
grep -qxF "${SAMPLE}" "${SAMPLES}" || { echo "ERROR: ${SAMPLE} is not in ${SAMPLES}"; exit 1; }
echo "individual: ${SAMPLE}"

mkdir -p "${OUTDIR}"
WORK=$(mktemp -d "${OUTDIR}/.work.${SAMPLE}.XXXXXX")
trap 'rm -rf "${WORK}"' EXIT

# ------------------------------------------------------------
# Assemble the consensus in chromosome order and total the counts
# ------------------------------------------------------------

awk '{sub(/\r$/, "")} NF && $1 != "chrZ" {print $1 "\t" $2}' "${CHROMS}" > "${WORK}/autosomes.tsv"
NAUTO=$(wc -l < "${WORK}/autosomes.tsv")
: > "${WORK}/consensus.fa"
NCALL=0; NHET=0
while read -r C S; do
    F="${CONSENSUS}/${SAMPLE}/${C}.fa"
    CT="${CONSENSUS}/counts/${C}.tsv"
    [[ -s "${F}" && -s "${CT}" ]] || { echo "ERROR: missing ${F} or ${CT}; has psmc_consensus_sequences.sh finished?"; exit 1; }
    [[ "$(head -1 "${F}")" == ">${S}" ]] || { echo "ERROR: ${F} is not ${S}"; exit 1; }
    cat "${F}" >> "${WORK}/consensus.fa"
    read -r C1 H1 < <(awk -F'\t' -v s="${SAMPLE}" '$1 == s {print $2, $3}' "${CT}")
    [[ -n "${C1:-}" ]] || { echo "ERROR: ${SAMPLE} not in ${CT}"; exit 1; }
    NCALL=$((NCALL + C1)); NHET=$((NHET + H1))
done < "${WORK}/autosomes.tsv"
echo "autosomes: ${NAUTO}; callable ${NCALL}; het ${NHET}"
[[ "${NCALL}" -ge "${MIN_CALLABLE}" ]] || { echo "ERROR: only ${NCALL} callable sites"; exit 1; }

# ------------------------------------------------------------
# psmcfa
# ------------------------------------------------------------

"${SOFT}/utils/fq2psmcfa" "${WORK}/consensus.fa" > "${WORK}/psmcfa" 2> "${WORK}/err.fq2psmcfa" \
    || { echo "ERROR: fq2psmcfa failed:"; cat "${WORK}/err.fq2psmcfa"; exit 1; }
[[ -s "${WORK}/psmcfa" ]] || { echo "ERROR: empty psmcfa (every chromosome dropped?)"; exit 1; }
grep '^>' "${WORK}/psmcfa" | sed 's/^>//' > "${WORK}/kept.txt"
NKEPT=$(wc -l < "${WORK}/kept.txt")
DROPPED=$(cut -f2 "${WORK}/autosomes.tsv" | grep -vxFf "${WORK}/kept.txt" | tr '\n' ',' | sed 's/,$//' || true)
echo "chromosomes in psmcfa: ${NKEPT} of ${NAUTO}${DROPPED:+ (dropped by fq2psmcfa for too little callable sequence: ${DROPPED})}"
NK=$(grep -v '^>' "${WORK}/psmcfa" | tr -cd 'K' | wc -c)
NT=$(grep -v '^>' "${WORK}/psmcfa" | tr -cd 'T' | wc -c)
echo "bins: heterozygous ${NK}, homozygous ${NT}"
[[ "${NK}" -ge "${MIN_HETBINS}" ]] || { echo "ERROR: only ${NK} heterozygous bins"; exit 1; }

printf "sample\tcallable\thet\thet_per_callable\tchromosomes_in_psmcfa\tdropped\thet_bins\thom_bins\n%s\t%d\t%d\t%s\t%d\t%s\t%d\t%d\n" \
    "${SAMPLE}" "${NCALL}" "${NHET}" "$(awk -v c="${NCALL}" -v h="${NHET}" 'BEGIN {printf "%.8f", (c ? h/c : 0)}')" \
    "${NKEPT}" "${DROPPED:-none}" "${NK}" "${NT}" > "${WORK}/het.tsv"

# ------------------------------------------------------------
# PSMC across starting values, with a convergence check on each
# ------------------------------------------------------------

echo
echo "=== PSMC, pattern ${PATTERN}, ${PSMC_N} iterations ==="
NFIT=0
for R in "${R_VALUES[@]}"; do
    O="${WORK}/${SAMPLE}.r${R}.psmc"
    "${SOFT}/psmc" -N"${PSMC_N}" -t15 -r "${R}" -p "${PATTERN}" -o "${O}" "${WORK}/psmcfa" > /dev/null 2> "${WORK}/err.psmc.${R}" || true
    if [[ ! -s "${O}" ]]; then
        printf "  -r %-5s no output: %s\n" "${R}" "$(head -c 200 "${WORK}/err.psmc.${R}")"
        continue
    fi
    ### A fitted run has several distinct lambda values and no overflow
    ### sentinel in the QD lines. A run where lambda never leaves 1 has not
    ### fitted and must not be plotted.
    NL=$(awk '$1 == "RS" {print $4}' "${O}" | sort -u | wc -l)
    BAD=$(grep -c -- "-1000000000000000\|-1e+308" "${O}" || true)
    TR=$(grep "^TR" "${O}" | tail -1)
    RATIO=$(echo "${TR}" | awk '{ if ($3 > 0) printf "%.2f", $2/$3; else print "NA" }')
    if [[ "${NL}" -ge 5 && "${BAD}" -eq 0 ]]; then
        printf "  -r %-5s FITTED    lambdas=%-5s %s  fitted ratio=%s\n" "${R}" "${NL}" "${TR}" "${RATIO}"
        NFIT=$((NFIT + 1))
    else
        printf "  -r %-5s unfitted  lambdas=%-5s overflow lines=%s\n" "${R}" "${NL}" "${BAD}"
        mv "${O}" "${O}.unfitted"
    fi
done
echo
echo "starting values that converged: ${NFIT} of ${#R_VALUES[@]}"
[[ "${NFIT}" -gt 0 ]] || { echo "ERROR: no starting value converged for ${SAMPLE}; nothing written"; exit 1; }

# ------------------------------------------------------------
# At least one fit: replace this individual's earlier outputs
# ------------------------------------------------------------

gzip -c "${WORK}/consensus.fa" > "${WORK}/consensus.fa.gz"
rm -f "${OUTDIR}/${SAMPLE}".r*.psmc "${OUTDIR}/${SAMPLE}".r*.psmc.unfitted
mv "${WORK}/consensus.fa.gz" "${OUTDIR}/${SAMPLE}.consensus.fa.gz"
mv "${WORK}/psmcfa" "${OUTDIR}/${SAMPLE}.psmcfa"
mv "${WORK}/het.tsv" "${OUTDIR}/${SAMPLE}.het.tsv"
for O in "${WORK}/${SAMPLE}".r*.psmc "${WORK}/${SAMPLE}".r*.psmc.unfitted; do
    [[ -e "${O}" ]] && mv "${O}" "${OUTDIR}/"
done

echo "Wrote ${OUTDIR}/${SAMPLE}.{consensus.fa.gz,psmcfa,het.tsv} and ${NFIT} fitted PSMC runs"
echo "Finished: $(date)"
