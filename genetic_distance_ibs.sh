#!/usr/bin/env bash
# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# genetic_distance_ibs.sh. Computes pairwise 1-IBS distance and IBS
# similarity between individuals with PLINK from the full SNP set, for the
# isolation-by-distance and isolation-by-environment analysis, and writes a
# thinned PLINK set for the comparison of distance metrics in R.
#
# Inputs:  $SNP_PLINK.{bed,bim,fam} (the full SNP set in PLINK format),
#          $KEEP (default <repo>/inputs/sample_list_quino.txt)
# Outputs: $OUT_DIR/landscape/quino_ibd.mdist (1-IBS distance, square matrix),
#          $OUT_DIR/landscape/quino_ibd.mdist.id (row order),
#          $OUT_DIR/landscape/quino_ibd.mibs and quino_ibd.mibs.id (IBS matrix),
#          $OUT_DIR/landscape/quino_ibd_thin.{bed,bim,fam} (thinned PLINK set)
#          and quino_ibd_thin.traw (its allele dosages)
# Usage:   bash genetic_distance_ibs.sh
#
# Individual-based rather than locality-based. Most Quino localities hold few
# individuals, so locality allele frequencies would be poorly estimated, and
# a minimum-n filter would discard most localities. Individual pairs give far
# more comparisons, and the resulting non-independence is what MLPE is built
# to handle.
#
# The keep list is inputs/sample_list_quino.txt, and the script stops unless
# exactly those individuals are present. The full SNP set in PLINK format is
# used, made from the same VCF as every other variant-based analysis.
#
# Not LD pruned. Pruning is for analyses that need independent markers; a
# distance matrix is a summary across markers and benefits from all of them.
# No individuals are removed here; relatedness is assessed in
# kinship_and_related_pairs.R.
#
# PLINK's 1-IBS distance is the primary metric, with the IBS matrix written
# beside it. A thinned subset is also written so that alternative metrics
# (proportion of shared alleles, Euclidean distance on allele dosages,
# Rousset's a) can be compared in genetic_distance_metric_comparison.R, to
# test whether the choice of metric affects the result.
#
# flat-missing. PLINK's default handling of missing calls rescales each
# pair's distance using overall missingness rather than the markers that pair
# actually shares, so an individual with a lower call rate shifts every
# distance it takes part in. The depth bounds are per individual, so call
# rates differ between individuals by design, and that shift would enter a
# matrix that is then regressed on geography and environment, where a
# coverage effect could appear as isolation by distance. With flat-missing
# each pair's distance is the plain mean over the markers both individuals
# were called at, which is the quantity the methods describe and the one an
# independent recomputation from the .bed can confirm.
#
# Settings can be overridden from the environment: DATA_DIR, OUT_DIR,
# SNP_PLINK, KEEP, THIN_N, THIN_SEED, EXPECT, and THREADS.


set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DATA_DIR="${DATA_DIR:-${REPO}/data}"
OUT_DIR="${OUT_DIR:-${REPO}/results}"
SNP_PLINK="${SNP_PLINK:-${DATA_DIR}/quino_snps_filtered}"
KEEP="${KEEP:-${REPO}/inputs/sample_list_quino.txt}"
OUTDIR="${OUT_DIR}/landscape"
THIN_N="${THIN_N:-500000}"   # markers in the subset transferred to R
THIN_SEED="${THIN_SEED:-1}"
EXPECT="${EXPECT:-59}"
THREADS="${THREADS:-4}"

echo "Started: $(date)"

command -v plink > /dev/null 2>&1 || { echo "ERROR: plink not on PATH"; exit 1; }
for E in bed bim fam; do
    [[ -s "${SNP_PLINK}.${E}" ]] || { echo "ERROR: missing ${SNP_PLINK}.${E}; has biallelic_snp_set_and_ld_pruning.sh finished?"; exit 1; }
done
[[ -s "${KEEP}" ]] || { echo "ERROR: missing ${KEEP}"; exit 1; }

NSNP=$(wc -l < "${SNP_PLINK}.bim")
NIND=$(wc -l < "${SNP_PLINK}.fam")
NKEEP=$(wc -l < "${KEEP}")
echo "variant set: ${NSNP} SNPs, ${NIND} individuals; keep list: ${NKEEP}"
[[ "${NKEEP}" -eq "${EXPECT}" ]] || { echo "ERROR: keep list holds ${NKEEP} individuals, expected ${EXPECT}"; exit 1; }
[[ "${NIND}" -eq "${NKEEP}" ]] || { echo "ERROR: fileset holds ${NIND} individuals, keep list ${NKEEP}"; exit 1; }
### Every individual in the fileset must be in the keep list, and the reverse
if ! diff <(awk '{print $2}' "${SNP_PLINK}.fam" | sort) <(sort "${KEEP}") > /dev/null; then
    echo "ERROR: the fileset and the keep list name different individuals"; exit 1
fi

mkdir -p "${OUTDIR}"
WORK=$(mktemp -d "${OUTDIR}/.work.XXXXXX")
trap 'rm -rf "${WORK}"' EXIT
cd "${WORK}"

echo
echo "computing 1-IBS and IBS matrices over ${NSNP} SNPs, pairwise complete (flat-missing)"
plink --bfile "${SNP_PLINK}" --allow-extra-chr \
      --distance square 1-ibs ibs flat-missing --out quino_ibd --threads "${THREADS}" \
      > plink_distance.log 2>&1 \
  || { echo "ERROR: plink distance failed:"; tail -15 plink_distance.log; exit 1; }
for E in mdist mdist.id mibs; do
    [[ -s "quino_ibd.${E}" ]] || { echo "ERROR: plink wrote no ${E}"; tail -15 plink_distance.log; exit 1; }
done

### The matrix must be square, symmetric, and zero on the diagonal
awk -v n="${NIND}" '
    { if (NF != n) {printf "ERROR: row %d has %d values, expected %d\n", NR, NF, n; exit 1}
      for (i = 1; i <= NF; i++) d[NR, i] = $i + 0
      if (d[NR, NR] > 1e-9) {printf "ERROR: diagonal at %d is %s, expected 0\n", NR, $NR; exit 1} }
    END {
      if (NR != n) {printf "ERROR: %d rows, expected %d\n", NR, n; exit 1}
      for (i = 1; i <= n; i++) for (j = 1; j <= n; j++)
        if (d[i, j] - d[j, i] > 1e-9 || d[j, i] - d[i, j] > 1e-9) {
          printf "ERROR: matrix is not symmetric at %d,%d\n", i, j; exit 1 }
      mn = 1; mx = 0
      for (i = 1; i <= n; i++) for (j = 1; j <= n; j++) if (i != j) {
        if (d[i, j] < mn) mn = d[i, j]; if (d[i, j] > mx) mx = d[i, j] }
      printf "  off-diagonal 1-IBS distance: %.4f to %.4f\n", mn, mx
      if (mn < 0 || mx > 1) {print "ERROR: distances outside 0 to 1"; exit 1} }' quino_ibd.mdist \
  || exit 1

### The row order file must match the fileset, since the matrix carries no names
diff <(awk '{print $2}' quino_ibd.mdist.id) <(awk '{print $2}' "${SNP_PLINK}.fam") > /dev/null \
  || { echo "ERROR: the matrix row order does not match the fileset"; exit 1; }

echo
if [[ "${NSNP}" -gt "${THIN_N}" ]]; then
    echo "thinning to ${THIN_N} markers for the metric comparison in R"
    plink --bfile "${SNP_PLINK}" --allow-extra-chr --thin-count "${THIN_N}" --seed "${THIN_SEED}" \
          --make-bed --out quino_ibd_thin --threads "${THREADS}" > plink_thin.log 2>&1 \
      || { echo "ERROR: plink thinning failed:"; tail -15 plink_thin.log; exit 1; }
else
    echo "the set holds ${NSNP} SNPs, fewer than ${THIN_N}, so it is copied whole"
    for E in bed bim fam; do cp "${SNP_PLINK}.${E}" "quino_ibd_thin.${E}"; done
fi
NTHIN=$(wc -l < quino_ibd_thin.bim)
[[ "${NTHIN}" -gt 0 ]] || { echo "ERROR: the thinned set is empty"; exit 1; }
[[ $(wc -l < quino_ibd_thin.fam) -eq "${NIND}" ]] || { echo "ERROR: the thinned set lost individuals"; exit 1; }

# Allele dosages of the thinned set, one row per marker, which
# genetic_distance_metric_comparison.R reads
plink --bfile quino_ibd_thin --allow-extra-chr --recode A-transpose \
      --out quino_ibd_thin > plink_traw.log 2>&1 \
  || { echo "ERROR: plink export failed:"; tail -15 plink_traw.log; exit 1; }
[[ -s quino_ibd_thin.traw ]] || { echo "ERROR: plink wrote no traw"; exit 1; }

for F in quino_ibd.mdist quino_ibd.mdist.id quino_ibd.mibs quino_ibd.mibs.id \
         quino_ibd_thin.bed quino_ibd_thin.bim quino_ibd_thin.fam quino_ibd_thin.traw; do
    [[ -e "${F}" ]] && mv "${F}" "${OUTDIR}/"
done
cd - > /dev/null

set +eu +o pipefail
echo
echo "individuals:   ${NIND}"
echo "SNPs used:     ${NSNP}"
echo "thinned set:   ${NTHIN} markers"
echo "Wrote ${OUTDIR}/quino_ibd.{mdist,mdist.id,mibs} and quino_ibd_thin.{bed,bim,fam,traw}"
echo "Finished: $(date)"
