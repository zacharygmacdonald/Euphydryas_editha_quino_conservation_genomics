#!/usr/bin/env bash
# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize and format this script.

# ============================================================
#  clustering_admixture.sh. ADMIXTURE on the same LD-pruned set as clustering_faststructure.sh.
# WHY BOTH METHODS. fastSTRUCTURE and ADMIXTURE fit the same model, individual
# ancestry as a mixture of K sources, but differ in how: variational inference
# with a prior on ancestry proportions against maximum likelihood with none. A
# prior can pull weak structure toward a single component, so agreement
# between them is evidence the result is not an artefact of either method.
# ONE ARRAY TASK PER K. Every K and seed in one job takes 17 hours and 50
# minutes for 3.5 million SNPs, and the pruned set is 4.8 million, which would
# not fit a one-day limit. Each K is a task running its own seeds, and
# MODE=combine assembles the tables afterwards.
# CHOOSING K. ADMIXTURE selects K by cross-validation: the data are split into
# folds, each masked in turn, and the model scored on its ability to predict
# the masked genotypes. The K with the lowest error is preferred. A curve that
# is flat or rises from K = 1 indicates no structure to partition.
# REPLICATES. Maximum likelihood can converge to different optima from
# different seeds, so each K is run several times and the run with the highest
# likelihood is kept. The number of distinct optima is reported, since
# disagreement means the likelihood surface is flat and K poorly determined.
# CHROMOSOME NAMES. ADMIXTURE requires an integer in the first column of the
#.bim and rejects scaffold accessions. A copy is made with each accession
# replaced by its index, which affects nothing else, since ADMIXTURE ignores
# position. The mapping is written out so the copy can be traced back.
# EACH TASK WORKS IN ITS OWN DIRECTORY, because ADMIXTURE names its output
# after the input and K alone, so concurrent tasks sharing a directory would
# overwrite each other. One shared work directory would be safe only if every
# K ran in series.
# OUTPUT NAMES, which the plotting code reads:
# quino.K<K>.Q, quino.K<K>.P, perK/K<K>.seed<S>.Q, cv_error.tsv, loglikelihood.tsv, and
# sample_order.txt.
# OUTDIR, KMAX, NREP, CV, KVAL, MODE, EXPECT, THREADS) so the same script runs
# on a small fileset.
# ============================================================


set -euo pipefail
BASE="${BASE:-..}"   # project root; override with BASE=/path
PRUNED="${PRUNED:-${BASE}/outputs/variants/quino_pruned}"
OUTDIR="${OUTDIR:-${BASE}/outputs/admixture}"
MODE="${MODE:-run}"

KMAX="${KMAX:-6}"
NREP="${NREP:-5}"          # random seeds per K
CV="${CV:-10}"             # cross-validation folds
EXPECT="${EXPECT:-59}"
THREADS="${THREADS:-${SLURM_CPUS_PER_TASK:-8}}"

echo "Started: $(date)"
echo "Host:    $(hostname)"
echo "mode:    ${MODE}"

command -v admixture > /dev/null 2>&1 || { echo "ERROR: admixture not on PATH"; exit 1; }
for E in bed bim fam; do
    [[ -s "${PRUNED}.${E}" ]] || { echo "ERROR: missing ${PRUNED}.${E}; has biallelic_snp_set_and_ld_pruning.sh finished?"; exit 1; }
done
NSNP=$(wc -l < "${PRUNED}.bim")
NIND=$(wc -l < "${PRUNED}.fam")
echo "pruned dataset: ${NSNP} SNPs, ${NIND} individuals"
[[ "${NIND}" -eq "${EXPECT}" ]] || { echo "ERROR: ${NIND} individuals, expected ${EXPECT}"; exit 1; }

mkdir -p "${OUTDIR}/perK"
WORK=$(mktemp -d "${OUTDIR}/.work.XXXXXX")
trap 'rm -rf "${WORK}"' EXIT

# ============================================================
# MODE=combine: assemble the tables and choose K
# ============================================================

if [[ "${MODE}" == "combine" ]]; then
    printf "K\tseed\tcv_error\n"      > "${WORK}/cv_error.tsv"
    printf "K\tseed\tloglikelihood\n" > "${WORK}/loglikelihood.tsv"
    for K in $(seq 1 "${KMAX}"); do
        for F in "${OUTDIR}/perK/K${K}.cv.tsv" "${OUTDIR}/perK/K${K}.ll.tsv" "${OUTDIR}/quino.K${K}.Q" "${OUTDIR}/quino.K${K}.P"; do
            [[ -s "${F}" ]] || { echo "ERROR: missing ${F}; has every K finished?"; exit 1; }
        done
        cat "${OUTDIR}/perK/K${K}.cv.tsv" >> "${WORK}/cv_error.tsv"
        cat "${OUTDIR}/perK/K${K}.ll.tsv" >> "${WORK}/loglikelihood.tsv"
        ### The Q matrix must be one row per individual and K columns summing to one
        awk -v k="${K}" -v n="${EXPECT}" '
            { if (NF != k) {print "ERROR: K=" k " Q row " NR " has " NF " columns"; exit 1}
              s = 0; for (i = 1; i <= k; i++) s += $i
              if (s < 0.999 || s > 1.001) {print "ERROR: K=" k " Q row " NR " sums to " s; exit 1} }
            END { if (NR != n) {print "ERROR: K=" k " Q has " NR " rows, expected " n; exit 1} }' \
            "${OUTDIR}/quino.K${K}.Q" || exit 1
    done
    awk '{print $2}' "${PRUNED}.fam" > "${WORK}/sample_order.txt"
    mv "${WORK}/cv_error.tsv" "${OUTDIR}/cv_error.tsv"
    mv "${WORK}/loglikelihood.tsv" "${OUTDIR}/loglikelihood.tsv"
    mv "${WORK}/sample_order.txt" "${OUTDIR}/sample_order.txt"

    set +eu +o pipefail
    echo
    echo "=== cross-validation error by K ==="
    awk -F'\t' 'NR>1 && $3 != "NA" {s[$1]+=$3; n[$1]++
          if (!($1 in mn) || $3 < mn[$1]) mn[$1]=$3
          if (!($1 in mx) || $3 > mx[$1]) mx[$1]=$3}
        END {printf "%-4s %-10s %-10s %-10s\n", "K", "mean", "min", "max"
             for (k = 1; k <= '"${KMAX}"'; k++) if (k in n)
               printf "%-4d %-10.5f %-10.5f %-10.5f\n", k, s[k]/n[k], mn[k], mx[k]}' "${OUTDIR}/cv_error.tsv"
    BESTK=$(awk -F'\t' 'NR>1 && $3 != "NA" {s[$1]+=$3; n[$1]++} END {for (k in s) print s[k]/n[k], k}' \
            "${OUTDIR}/cv_error.tsv" | sort -g | head -1 | awk '{print $2}')
    echo
    echo "lowest mean cross-validation error at K = ${BESTK}"
    echo
    echo "=== ancestry assignment at K = 2 and K = 3 ==="
    for K in 2 3; do
        Q="${OUTDIR}/quino.K${K}.Q"
        [[ -s "${Q}" ]] || continue
        echo "  K=${K}:"
        awk -v k="${K}" '{for (i = 1; i <= k; i++) if ($i > 0.01) c[i]++
              mx = 0; for (i = 1; i <= k; i++) if ($i > mx) mx = $i
              if (mx < 0.99) mixed++}
            END {for (i = 1; i <= k; i++) printf "    component %d: %d individuals above 1%%\n", i, c[i]+0
                 printf "    individuals with any mixed ancestry: %d of %d\n", mixed+0, NR}' "${Q}"
    done
    echo
    echo "=== how stable is the grouping across seeds? ==="
    ### The Rand index: the fraction of individual PAIRS that two seeds agree
    ### about, counting a pair as together or apart. It needs no matching of
    ### cluster labels between runs, which is what makes it the right measure
    ### here, since ADMIXTURE numbers its clusters arbitrarily.
    for K in $(seq 2 "${KMAX}"); do
        ls "${OUTDIR}/perK/K${K}.seed"*.Q > /dev/null 2>&1 || {
            echo "  K=${K}: per-seed Q files not kept by this run"; continue; }
        awk -v k="${K}" '
            FNR == 1 { f++; n = 0 }
            { mx = 0; w = 1
              for (i = 1; i <= k; i++) if ($i > mx) { mx = $i; w = i }
              g[f, ++n] = w; N = n }
            END {
              pairs = 0; agree = 0; worst = 1
              for (a = 1; a < f; a++) for (b = a + 1; b <= f; b++) {
                p = 0; ag = 0
                for (i = 1; i < N; i++) for (j = i + 1; j <= N; j++) {
                  p++
                  if ((g[a, i] == g[a, j]) == (g[b, i] == g[b, j])) ag++ }
                r = ag / p; pairs++; agree += r
                if (r < worst) worst = r }
              if (pairs)
                printf "  K=%d: %d seeds, mean Rand index %.4f, lowest pair %.4f\n",
                       k, f, agree / pairs, worst }' "${OUTDIR}/perK/K${K}.seed"*.Q
    done
    echo
    echo "Wrote ${OUTDIR}/{cv_error.tsv,loglikelihood.tsv,sample_order.txt}"
    echo "Finished: $(date)"
    exit 0
fi

[[ "${MODE}" == "run" ]] || { echo "ERROR: MODE must be run or combine"; exit 1; }

# ============================================================
# MODE=run: one value of K, every seed
# ============================================================

K="${KVAL:-${SLURM_ARRAY_TASK_ID:-}}"
[[ -n "${K}" ]] || { echo "ERROR: no SLURM_ARRAY_TASK_ID and no KVAL"; exit 1; }
[[ "${K}" -ge 1 && "${K}" -le "${KMAX}" ]] || { echo "ERROR: K=${K} is outside 1 to ${KMAX}"; exit 1; }
echo "K:       ${K}, ${NREP} seeds, ${CV}-fold cross-validation, ${THREADS} threads"

### ADMIXTURE needs an integer chromosome column, and names its outputs after
### the input file, so each task copies the fileset into its own directory.
cd "${WORK}"
cp "${PRUNED}.bed" quino.bed
cp "${PRUNED}.fam" quino.fam
awk 'BEGIN{OFS="\t"} {if (!(($1) in seen)) {n++; seen[$1] = n} print $1, seen[$1] > "scaffold_map.tsv"; $1 = seen[$1]; print}' \
    "${PRUNED}.bim" > quino.bim
sort -u scaffold_map.tsv > scaffold_map.uniq.tsv
NSCAF=$(cut -f1 quino.bim | sort -un | wc -l)
echo "scaffolds renumbered: ${NSCAF}"
[[ "${NSCAF}" -gt 0 ]] || { echo "ERROR: renumbering produced no scaffolds"; exit 1; }
awk '$1 !~ /^[0-9]+$/ {print "ERROR: non-integer chromosome " $1 " after renumbering"; exit 1}' quino.bim || exit 1

: > "K${K}.cv.tsv"
: > "K${K}.ll.tsv"
BEST_LL=""; BEST_SEED=""
for S in $(seq 1 "${NREP}"); do
    LOG="seed${S}.log"
    admixture --cv="${CV}" -j"${THREADS}" -s "${S}" quino.bed "${K}" > "${LOG}" 2>&1 \
      || { echo "ERROR: admixture failed at K=${K} seed=${S}:"; tail -20 "${LOG}"; exit 1; }
    [[ -s "quino.${K}.Q" && -s "quino.${K}.P" ]] || { echo "ERROR: no output at K=${K} seed=${S}"; tail -20 "${LOG}"; exit 1; }
    mv "quino.${K}.Q" "seed${S}.Q"
    mv "quino.${K}.P" "seed${S}.P"

    CVE=$(grep -oP 'CV error \(K=\d+\): \K[0-9.]+' "${LOG}" || true)
    LL=$(grep -oP '^Loglikelihood: \K-?[0-9.]+' "${LOG}" | tail -1 || true)
    [[ -n "${CVE}" ]] || { echo "ERROR: no cross-validation error in ${LOG}"; tail -20 "${LOG}"; exit 1; }
    [[ -n "${LL}" ]]  || { echo "ERROR: no likelihood in ${LOG}"; tail -20 "${LOG}"; exit 1; }
    printf "%d\t%d\t%s\n" "${K}" "${S}" "${CVE}" >> "K${K}.cv.tsv"
    printf "%d\t%d\t%s\n" "${K}" "${S}" "${LL}"  >> "K${K}.ll.tsv"
    printf "  K=%d seed=%d  CV=%s  logL=%s\n" "${K}" "${S}" "${CVE}" "${LL}"

    ### Keep the run with the highest likelihood
    if [[ -z "${BEST_LL}" ]] || awk -v a="${LL}" -v b="${BEST_LL}" 'BEGIN {exit !(a > b)}'; then
        BEST_LL="${LL}"; BEST_SEED="${S}"
    fi
done

[[ -n "${BEST_SEED}" ]] || { echo "ERROR: no seed produced a likelihood"; exit 1; }
NOPT=$(awk '{printf "%.2f\n", $3}' "K${K}.ll.tsv" | sort -u | wc -l)
echo "  best seed ${BEST_SEED} (logL ${BEST_LL}); distinct optima across ${NREP} seeds: ${NOPT}"

### Shape check before anything is published
awk -v k="${K}" -v n="${NIND}" '
    { if (NF != k) {print "ERROR: Q row " NR " has " NF " columns, expected " k; exit 1}
      s = 0; for (i = 1; i <= k; i++) s += $i
      if (s < 0.999 || s > 1.001) {print "ERROR: Q row " NR " sums to " s; exit 1} }
    END { if (NR != n) {print "ERROR: Q has " NR " rows, expected " n; exit 1} }' "seed${BEST_SEED}.Q" || exit 1

### Every seed's Q is kept, not only the winner's. The best-likelihood
### solution says nothing about whether the other seeds found the SAME
### grouping of individuals, and that is the question a reader asks of any
### clustering result. Keeping them costs a few kilobytes per seed and means
### the stability can be measured later without repeating a six-hour run.
for S in $(seq 1 "${NREP}"); do
    [[ -s "seed${S}.Q" ]] || continue
    cp "seed${S}.Q" "${OUTDIR}/perK/K${K}.seed${S}.Q.tmp" \
      && mv "${OUTDIR}/perK/K${K}.seed${S}.Q.tmp" "${OUTDIR}/perK/K${K}.seed${S}.Q"
done
cp "seed${BEST_SEED}.Q" "${OUTDIR}/quino.K${K}.Q.tmp" && mv "${OUTDIR}/quino.K${K}.Q.tmp" "${OUTDIR}/quino.K${K}.Q"
cp "seed${BEST_SEED}.P" "${OUTDIR}/quino.K${K}.P.tmp" && mv "${OUTDIR}/quino.K${K}.P.tmp" "${OUTDIR}/quino.K${K}.P"
cp "K${K}.cv.tsv" "${OUTDIR}/perK/K${K}.cv.tsv.tmp" && mv "${OUTDIR}/perK/K${K}.cv.tsv.tmp" "${OUTDIR}/perK/K${K}.cv.tsv"
cp "K${K}.ll.tsv" "${OUTDIR}/perK/K${K}.ll.tsv.tmp" && mv "${OUTDIR}/perK/K${K}.ll.tsv.tmp" "${OUTDIR}/perK/K${K}.ll.tsv"
cp scaffold_map.uniq.tsv "${OUTDIR}/perK/K${K}.scaffold_map.tsv"
cd - > /dev/null

echo
echo "Wrote ${OUTDIR}/quino.K${K}.{Q,P} and ${OUTDIR}/perK/K${K}.{cv,ll}.tsv"
echo "Finished: $(date)"
