#!/usr/bin/env bash
# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize and format this script.

# ============================================================
#  clustering_faststructure.sh. fastSTRUCTURE on the LD-pruned variant set from biallelic_snp_set_and_ld_pruning.sh.
# Conversion to PLINK format and LD pruning happen in
# biallelic_snp_set_and_ld_pruning.sh, on the masked genotypes from
# genotype_and_site_filters.sh, so this script only runs fastSTRUCTURE.
# Nothing here re-filters or re-prunes: the pruned fileset is taken as given,
# which is also what the PCA in R reads.
# ONE ARRAY TASK PER REPLICATE. Five replicates of six values of K run in
# series would take over five hours on the 4.8 million pruned SNPs, for no
# reason, since the replicates are independent. Each
# replicate is now its own task, and each runs K = 1 to 6 with the replicate
# number as the seed, exactly as before.
# WHY REPLICATES. Variational inference converges to a local optimum that
# depends on its seed, so agreement across seeds is evidence that the
# structure found is a property of the data. chooseK.py is run within each
# replicate, and MODE=combine reports whether the replicates agree.
# chooseK REPORTS TWO CRITERIA, the K maximising marginal likelihood and the
# number of model components used to explain structure. They need not agree,
# and both are kept.
# OUTPUT LAYOUT, which the plotting code reads:
# one directory per replicate holding quino.<K>.meanQ, and sample_order.txt
# beside them, since the meanQ rows carry no identifiers.
# FAILURE. fastSTRUCTURE writes its outputs incrementally and can leave a
# partial set behind, so each task works in a temporary directory and moves
# the replicate into place only once every K has produced a meanQ of the
# right shape: 59 rows, K columns, each row summing to one.
# OUTDIR, KMAX, NREP, REP, MODE, EXPECT) so the same script runs on a small
# fileset.
# OUTPUTS
#   outputs/fastSTRUCTURE/replicate_<n>/quino.<K>.meanQ
#   outputs/fastSTRUCTURE/replicate_<n>/chooseK.txt
#   outputs/fastSTRUCTURE/sample_order.txt
#   outputs/fastSTRUCTURE/chooseK_summary.tsv   (MODE=combine)
# ============================================================


set -euo pipefail
BASE="${BASE:-..}"   # project root; override with BASE=/path
PRUNED="${PRUNED:-${BASE}/outputs/variants/quino_pruned}"
OUTDIR="${OUTDIR:-${BASE}/outputs/fastSTRUCTURE}"
MODE="${MODE:-run}"

KMAX="${KMAX:-6}"
NREP="${NREP:-5}"
EXPECT="${EXPECT:-59}"

echo "Started: $(date)"
echo "Host:    $(hostname)"
echo "mode:    ${MODE}"

for T in structure.py chooseK.py; do
    command -v "${T}" > /dev/null 2>&1 || { echo "ERROR: ${T} not on PATH"; exit 1; }
done
for E in bed bim fam; do
    [[ -s "${PRUNED}.${E}" ]] || { echo "ERROR: missing ${PRUNED}.${E}; has biallelic_snp_set_and_ld_pruning.sh finished?"; exit 1; }
done

NSNP=$(wc -l < "${PRUNED}.bim")
NIND=$(wc -l < "${PRUNED}.fam")
echo "pruned dataset: ${NSNP} SNPs, ${NIND} individuals"
[[ "${NIND}" -eq "${EXPECT}" ]] || { echo "ERROR: ${NIND} individuals, expected ${EXPECT}"; exit 1; }
[[ "${NSNP}" -gt 0 ]] || { echo "ERROR: no SNPs in ${PRUNED}.bim"; exit 1; }

mkdir -p "${OUTDIR}"
WORK=$(mktemp -d "${OUTDIR}/.work.XXXXXX")
trap 'rm -rf "${WORK}"' EXIT

# ============================================================
# MODE=combine: do the replicates agree?
# ============================================================

if [[ "${MODE}" == "combine" ]]; then
    printf "replicate\tcriterion\tK\n" > "${WORK}/chooseK_summary.tsv"
    N=0
    for R in $(seq 1 "${NREP}"); do
        F="${OUTDIR}/replicate_${R}/chooseK.txt"
        [[ -s "${F}" ]] || { echo "ERROR: missing ${F}; has every replicate finished?"; exit 1; }
        ### chooseK.py writes two lines, each ending in a value of K
        ML=$(grep -i 'marginal likelihood' "${F}" | grep -oE '[0-9]+$' | tail -1)
        MC=$(grep -i 'model complexity' "${F}" | grep -oE '[0-9]+$' | tail -1)
        [[ -n "${ML}" && -n "${MC}" ]] || { echo "ERROR: could not read both criteria from ${F}:"; cat "${F}"; exit 1; }
        printf "%d\tmarginal_likelihood\t%s\n%d\tmodel_complexity\t%s\n" "${R}" "${ML}" "${R}" "${MC}" >> "${WORK}/chooseK_summary.tsv"
        N=$((N + 1))
    done
    [[ "${N}" -eq "${NREP}" ]] || { echo "ERROR: ${N} of ${NREP} replicates found"; exit 1; }
    mv "${WORK}/chooseK_summary.tsv" "${OUTDIR}/chooseK_summary.tsv"
    set +eu +o pipefail
    echo
    echo "=== K chosen, by replicate ==="
    column -t "${OUTDIR}/chooseK_summary.tsv"
    echo
    awk -F'\t' 'NR>1 {v[$2"\t"$3]++} END {for (k in v) print k "\t" v[k]}' "${OUTDIR}/chooseK_summary.tsv" \
      | sort | awk -F'\t' '{printf "  %-22s K=%s in %d of '"${NREP}"' replicates\n", $1, $2, $3}'
    echo "Wrote ${OUTDIR}/chooseK_summary.tsv"
    echo "Finished: $(date)"
    exit 0
fi

[[ "${MODE}" == "run" ]] || { echo "ERROR: MODE must be run or combine"; exit 1; }

# ============================================================
# MODE=run: one replicate
# ============================================================

REP="${REP:-${SLURM_ARRAY_TASK_ID:-}}"
[[ -n "${REP}" ]] || { echo "ERROR: no SLURM_ARRAY_TASK_ID and no REP"; exit 1; }
[[ "${REP}" -ge 1 && "${REP}" -le "${NREP}" ]] || { echo "ERROR: replicate ${REP} is outside 1 to ${NREP}"; exit 1; }
echo "replicate: ${REP} (used as the seed), K = 1 to ${KMAX}"

PREFIX="${WORK}/quino"
for K in $(seq 1 "${KMAX}"); do
    echo "  K=${K} $(date +%T)"
    structure.py -K "${K}" --input="${PRUNED}" --output="${PREFIX}" --seed="${REP}" \
        > "${WORK}/K${K}.log" 2>&1 \
      || { echo "ERROR: structure.py failed at K=${K}:"; tail -20 "${WORK}/K${K}.log"; exit 1; }

    Q="${PREFIX}.${K}.meanQ"
    [[ -s "${Q}" ]] || { echo "ERROR: no meanQ at K=${K}"; tail -20 "${WORK}/K${K}.log"; exit 1; }
    ### Every row is one individual's ancestry proportions and must sum to one
    awk -v k="${K}" -v n="${NIND}" '
        { if (NF != k) {print "ERROR: row " NR " has " NF " columns, expected " k; exit 1}
          s = 0; for (i = 1; i <= k; i++) s += $i
          if (s < 0.999 || s > 1.001) {print "ERROR: row " NR " sums to " s; exit 1} }
        END { if (NR != n) {print "ERROR: " NR " rows, expected " n; exit 1} }' "${Q}" \
      || exit 1
done

chooseK.py --input="${PREFIX}" > "${WORK}/chooseK.txt" 2> "${WORK}/chooseK.err" \
  || { echo "ERROR: chooseK.py failed:"; cat "${WORK}/chooseK.err"; exit 1; }
[[ -s "${WORK}/chooseK.txt" ]] || { echo "ERROR: chooseK.py wrote nothing"; exit 1; }
grep -qi 'marginal likelihood' "${WORK}/chooseK.txt" || { echo "ERROR: chooseK.py output lacks the marginal likelihood line:"; cat "${WORK}/chooseK.txt"; exit 1; }

### Sample order, since the meanQ rows carry no identifiers
awk '{print $2}' "${PRUNED}.fam" > "${WORK}/sample_order.txt"
[[ $(wc -l < "${WORK}/sample_order.txt") -eq "${NIND}" ]] || { echo "ERROR: sample order does not match the fileset"; exit 1; }

# All checks passed: replace this replicate's directory
RDIR="${OUTDIR}/replicate_${REP}"
rm -rf "${RDIR}.old"
[[ -d "${RDIR}" ]] && mv "${RDIR}" "${RDIR}.old"
mkdir -p "${RDIR}"
mv "${PREFIX}".*.meanQ "${PREFIX}".*.meanP "${RDIR}/" 2>/dev/null || mv "${PREFIX}".*.meanQ "${RDIR}/"
mv "${WORK}/chooseK.txt" "${RDIR}/"
cp "${WORK}/sample_order.txt" "${RDIR}/"
mv "${WORK}/sample_order.txt" "${OUTDIR}/sample_order.txt"
rm -rf "${RDIR}.old"

set +eu +o pipefail
echo
echo "=== replicate ${REP} ==="
cat "${RDIR}/chooseK.txt"
echo
echo "meanQ files: $(ls "${RDIR}"/*.meanQ | wc -l) of ${KMAX}"
echo "Wrote ${RDIR}"
echo "Finished: $(date)"
