#!/usr/bin/env bash
# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# clustering_admixture.sh. Runs ADMIXTURE with cross-validation on the
# LD-pruned SNP set at K = 1 to KMAX, several seeds per K, keeps the
# highest-likelihood run at each K, and tabulates cross-validation error,
# log-likelihood, and the agreement between seeds.
#
# Inputs:  $PRUNED.{bed,bim,fam} (the LD-pruned SNP set)
# Outputs: $OUT_DIR/admixture/quino.K<K>.{Q,P},
#          $OUT_DIR/admixture/perK/K<K>.seed<S>.Q,
#          $OUT_DIR/admixture/perK/K<K>.{cv,ll}.tsv,
#          $OUT_DIR/admixture/perK/K<K>.scaffold_map.tsv,
#          $OUT_DIR/admixture/{cv_error.tsv,loglikelihood.tsv,sample_order.txt}
# Usage:   bash clustering_admixture.sh [K | combine]
#          With no argument, every K from 1 to KMAX is run in turn, stopping
#          at the first failure, and then the combine step. A value of K runs
#          that K only; combine runs only the combine step.
#
# Two methods. fastSTRUCTURE and ADMIXTURE fit the same model, individual
# ancestry as a mixture of K sources, but differ in how: variational inference
# with a prior on ancestry proportions against maximum likelihood with none. A
# prior can pull weak structure toward a single component, so agreement
# between them is evidence the result is not an artifact of either method.
#
# Each K runs its own seeds, and the combine step assembles the tables
# afterwards.
#
# Choosing K. ADMIXTURE selects K by cross-validation: the data are split into
# folds, each masked in turn, and the model scored on its ability to predict
# the masked genotypes. The K with the lowest error is preferred. A curve that
# is flat or rises from K = 1 indicates no structure to partition.
#
# Replicates. Maximum likelihood can converge to different optima from
# different seeds, so each K is run several times and the run with the highest
# likelihood is kept. The number of distinct optima is reported, since
# disagreement means the likelihood surface is flat and K poorly determined.
#
# Chromosome names. ADMIXTURE requires an integer in the first column of the
# .bim and rejects scaffold accessions. A copy is made with each accession
# replaced by its index, which affects nothing else, since ADMIXTURE ignores
# position. The mapping is written out so the copy can be traced back.
# Each K works in its own directory, because ADMIXTURE names its output
# after the input and K alone, so concurrent runs sharing a directory would
# overwrite each other.
#
# Output names (package_paper_data.R reads the Q matrices, cv_error.tsv, and
# sample_order.txt): quino.K<K>.Q, quino.K<K>.P, perK/K<K>.seed<S>.Q,
# cv_error.tsv, loglikelihood.tsv, and sample_order.txt.
#
# Settings can be overridden from the environment: DATA_DIR, OUT_DIR, PRUNED,
# KMAX, NREP, CV, EXPECT, and THREADS.


set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DATA_DIR="${DATA_DIR:-${REPO}/data}"
OUT_DIR="${OUT_DIR:-${REPO}/results}"
PRUNED="${PRUNED:-${DATA_DIR}/quino_snps_ldpruned}"
OUTDIR="${OUT_DIR}/admixture"
### The argument: a value of K, combine, or nothing for every K followed by
### the combine step
ARG="${1:-}"
if [[ -z "${ARG}" ]]; then MODE=all
elif [[ "${ARG}" == "combine" ]]; then MODE=combine
else MODE=run; K="${ARG}"
fi

KMAX="${KMAX:-6}"
NREP="${NREP:-5}"          # random seeds per K
CV="${CV:-10}"             # cross-validation folds
EXPECT="${EXPECT:-59}"
THREADS="${THREADS:-8}"

echo "Started: $(date)"
echo "mode:    ${MODE}"

command -v admixture > /dev/null 2>&1 || { echo "ERROR: admixture not on PATH"; exit 1; }
for E in bed bim fam; do
    [[ -s "${PRUNED}.${E}" ]] || { echo "ERROR: missing ${PRUNED}.${E}; has biallelic_snp_set_and_ld_pruning.sh finished?"; exit 1; }
done
NSNP=$(wc -l < "${PRUNED}.bim")
NIND=$(wc -l < "${PRUNED}.fam")
echo "pruned dataset: ${NSNP} SNPs, ${NIND} individuals"
[[ "${NIND}" -eq "${EXPECT}" ]] || { echo "ERROR: ${NIND} individuals, expected ${EXPECT}"; exit 1; }

### No argument: each K in turn, then the combine step. set -e stops at the
### first K that fails, before the combine step.
if [[ "${MODE}" == "all" ]]; then
    for KK in $(seq 1 "${KMAX}"); do
        bash "${BASH_SOURCE[0]}" "${KK}"
    done
    bash "${BASH_SOURCE[0]}" combine
    exit 0
fi

mkdir -p "${OUTDIR}/perK"
WORK=$(mktemp -d "${OUTDIR}/.work.XXXXXX")
trap 'rm -rf "${WORK}"' EXIT

# combine: assemble the tables and choose K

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
    ### The Rand index: the fraction of individual pairs that two seeds agree
    ### about, counting a pair as together or apart. It needs no matching of
    ### cluster labels between runs, which suits ADMIXTURE, since it numbers
    ### its clusters arbitrarily.
    for K in $(seq 2 "${KMAX}"); do
        ls "${OUTDIR}/perK/K${K}.seed"*.Q > /dev/null 2>&1 || {
            echo "  K=${K}: no per-seed Q files found"; continue; }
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

# One value of K, every seed

[[ "${K}" =~ ^[0-9]+$ ]] || { echo "ERROR: the argument must be a value of K or combine, not ${K}"; exit 1; }
[[ "${K}" -ge 1 && "${K}" -le "${KMAX}" ]] || { echo "ERROR: K=${K} is outside 1 to ${KMAX}"; exit 1; }
echo "K:       ${K}, ${NREP} seeds, ${CV}-fold cross-validation, ${THREADS} threads"

### ADMIXTURE needs an integer chromosome column, and names its outputs after
### the input file, so each K copies the fileset into its own directory.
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

### Shape check before anything is moved into place
awk -v k="${K}" -v n="${NIND}" '
    { if (NF != k) {print "ERROR: Q row " NR " has " NF " columns, expected " k; exit 1}
      s = 0; for (i = 1; i <= k; i++) s += $i
      if (s < 0.999 || s > 1.001) {print "ERROR: Q row " NR " sums to " s; exit 1} }
    END { if (NR != n) {print "ERROR: Q has " NR " rows, expected " n; exit 1} }' "seed${BEST_SEED}.Q" || exit 1

### Every seed's Q is kept, not only the best-likelihood one, since that one
### says nothing about whether the other seeds found the same grouping of
### individuals. The combine step measures that agreement from these files.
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
