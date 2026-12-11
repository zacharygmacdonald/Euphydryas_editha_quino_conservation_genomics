#!/usr/bin/env bash
# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize and format this script.

# ============================================================
#  linkage_disequilibrium_decay.sh. How far linkage disequilibrium extends, from the variant set.
# WHY IT MATTERS. Structure, principal components, and kinship assume markers
# are close to independent. Pruning removes correlated pairs, but only pairs
# that fall inside the search window are ever tested, so the window must be
# wider than the distance over which LD persists. That distance is not known
# for this species, so it is measured rather than assumed. The answer feeds
# back into the pruning window used in biallelic_snp_set_and_ld_pruning.sh.
# r2 is computed between pairs of SNPs within 200 kb on the largest autosome,
# binned by distance. One chromosome suffices, since LD decay reflects
# recombination rate and effective size, both genome-wide properties.
# THE MARKERS ARE THINNED FIRST. Asking for every pair within 200 kb is not
# feasible on this call set: it holds 24 million SNPs, about 42 per kb, so each
# SNP has roughly 8,000 partners within 200 kb and the genome-wide total runs
# to billions of pairs and tens of gigabytes of text. Thinning to a fixed number
# of markers, with a fixed seed so the result is reproducible, leaves r2
# against distance unbiased: it reduces how many pairs fall in each distance
# bin, not the value of r2 within a bin. NTHIN markers still give thousands of
# pairs per bin, which the reported counts confirm.
# MAF 0.05 is applied before thinning. Low-frequency
# variants have near-zero r2 with everything and would drag the curve toward
# background.
# CHROMS, FAI, OUTDIR, MAXKB, BIN_BP, NTHIN, MINMAF, SCAF) so the same script
# runs on small inputs.
# OUTPUTS
#   outputs/ld_decay/ld_decay_<chr>.tsv   distance, mean r2, pairs
#   outputs/ld_decay/ld_summary.txt       half-decay and background distances
# ============================================================


set -euo pipefail
BASE="${BASE:-..}"   # project root; override with BASE=/path
VCF="${VCF:-${BASE}/outputs/variants/quino_variants.vcf.gz}"
CHROMS="${CHROMS:-${BASE}/all_sites/chromosomes.txt}"
FAI="${FAI:-${BASE}/reference/ilEupEdit1.0.hap1.fna.fai}"
OUTDIR="${OUTDIR:-${BASE}/outputs/ld_decay}"

MAXKB="${MAXKB:-200}"        # furthest pair distance considered
BIN_BP="${BIN_BP:-500}"      # bin width for the decay curve
MINMAF="${MINMAF:-0.05}"
NTHIN="${NTHIN:-60000}"      # markers kept on the chosen autosome
THIN_SEED="${THIN_SEED:-1}"
THREADS="${THREADS:-${SLURM_CPUS_PER_TASK:-4}}"

echo "Started: $(date)"
echo "Host:    $(hostname)"

command -v plink > /dev/null 2>&1 || { echo "ERROR: plink not on PATH"; exit 1; }
for F in "${VCF}" "${CHROMS}" "${FAI}"; do
    [[ -s "${F}" ]] || { echo "ERROR: missing ${F}; has biallelic_snp_set_and_ld_pruning.sh finished?"; exit 1; }
done

mkdir -p "${OUTDIR}"
WORK=$(mktemp -d "${OUTDIR}/.work.XXXXXX")
trap 'rm -rf "${WORK}"' EXIT

### The largest autosome, unless one was named
if [[ -z "${SCAF:-}" ]]; then
    SCAF=$(awk 'NR==FNR {len[$1] = $2; next} {sub(/\r$/, "")} NF && $1 != "chrZ" {print len[$2] + 0, $2}' \
           "${FAI}" "${CHROMS}" | sort -k1,1nr | head -1 | awk '{print $2}')
fi
[[ -n "${SCAF}" ]] || { echo "ERROR: could not choose an autosome"; exit 1; }
CHR=$(awk -v s="${SCAF}" '{sub(/\r$/, "")} $2 == s {print $1; exit}' "${CHROMS}")
[[ -n "${CHR}" ]] || { echo "ERROR: ${SCAF} is not in ${CHROMS}"; exit 1; }
LEN=$(awk -v s="${SCAF}" '$1 == s {print $2; exit}' "${FAI}")
echo "autosome: ${CHR} (${SCAF}, ${LEN} bp)"

cd "${WORK}"
plink --vcf "${VCF}" --chr "${SCAF}" --allow-extra-chr --double-id \
      --set-missing-var-ids @:# --maf "${MINMAF}" \
      --make-bed --out chr --threads "${THREADS}" > plink_convert.log 2>&1 \
  || { echo "ERROR: plink conversion failed:"; tail -15 plink_convert.log; exit 1; }
NSNP=$(wc -l < chr.bim)
echo "SNPs on ${CHR} at MAF >= ${MINMAF}: ${NSNP}"
[[ "${NSNP}" -gt 1000 ]] || { echo "ERROR: only ${NSNP} SNPs, too few for a decay curve"; exit 1; }

### Thin to a workable number of markers, reproducibly
if [[ "${NSNP}" -gt "${NTHIN}" ]]; then
    plink --bfile chr --allow-extra-chr --thin-count "${NTHIN}" --seed "${THIN_SEED}" \
          --make-bed --out thin --threads "${THREADS}" > plink_thin.log 2>&1 \
      || { echo "ERROR: plink thinning failed:"; tail -15 plink_thin.log; exit 1; }
    NTHINNED=$(wc -l < thin.bim)
    echo "thinned to ${NTHINNED} markers (seed ${THIN_SEED}), about 1 per $((LEN / NTHINNED)) bp"
    SET=thin
else
    echo "fewer than ${NTHIN} SNPs, so no thinning"
    SET=chr
fi

### Every pair within MAXKB. --ld-window is set high so the SNP-count limit
### never binds, and --ld-window-r2 0 keeps weak pairs, which the curve needs.
plink --bfile "${SET}" --allow-extra-chr \
      --r2 --ld-window-kb "${MAXKB}" --ld-window 999999 --ld-window-r2 0 \
      --out ld --threads "${THREADS}" > plink_ld.log 2>&1 \
  || { echo "ERROR: plink r2 failed:"; tail -15 plink_ld.log; exit 1; }
[[ -s ld.ld ]] || { echo "ERROR: plink wrote no pairs"; tail -15 plink_ld.log; exit 1; }
NPAIR=$(( $(wc -l < ld.ld) - 1 ))
echo "pairs within ${MAXKB} kb: ${NPAIR}"
[[ "${NPAIR}" -gt 1000 ]] || { echo "ERROR: only ${NPAIR} pairs"; exit 1; }

### Mean r2 by distance bin. The.ld columns are CHR_A BP_A SNP_A CHR_B BP_B SNP_B R2
awk -v b="${BIN_BP}" 'NR > 1 {
        d = $5 - $2; if (d < 0) d = -d
        k = int(d / b); s[k] += $7; n[k]++ }
     END { for (k in s) printf "%d\t%.6f\t%d\n", k * b, s[k] / n[k], n[k] }' ld.ld \
  | sort -k1,1n > decay.tsv
[[ -s decay.tsv ]] || { echo "ERROR: no decay curve produced"; exit 1; }

### Background is the mean r2 over the furthest quarter of the window, and the
### decay distance is where the curve first falls within 10% of it.
BG=$(awk -v m="${MAXKB}" '$1 >= m * 1000 * 0.75 {s += $2; n++} END {if (n) printf "%.6f", s / n; else print "NA"}' decay.tsv)
R0=$(awk 'NR == 1 {printf "%.6f", $2; exit}' decay.tsv)
DECAY=$(awk -v bg="${BG}" '$2 <= bg * 1.1 {print $1; exit}' decay.tsv)
HALF=$(awk -v r0="${R0}" '$2 <= r0 / 2 {print $1; exit}' decay.tsv)
{
    echo "autosome: ${CHR} (${SCAF}, ${LEN} bp)"
    echo "SNPs at MAF >= ${MINMAF}: ${NSNP}, markers used: $(wc -l < "${SET}.bim"), pairs: ${NPAIR}"
    echo "r2 in the first ${BIN_BP} bp bin: ${R0}"
    echo "background r2 (furthest quarter of ${MAXKB} kb): ${BG}"
    echo "distance at which r2 halves: ${HALF:-beyond ${MAXKB} kb} bp"
    echo "distance at which r2 reaches background: ${DECAY:-beyond ${MAXKB} kb} bp"
} > summary.txt

mv decay.tsv "${OUTDIR}/ld_decay_${CHR}.tsv"
mv summary.txt "${OUTDIR}/ld_summary.txt"
cd - > /dev/null

set +eu +o pipefail
echo
cat "${OUTDIR}/ld_summary.txt"
echo
echo "=== mean r2 by distance ==="
printf "%-10s %-10s %s\n" "dist_bp" "mean_r2" "pairs"
awk '$1 <= 5000 || $1 % 20000 == 0' "${OUTDIR}/ld_decay_${CHR}.tsv" | head -25 \
  | awk '{printf "%-10d %-10.5f %d\n", $1, $2, $3}'
echo
echo "Wrote ${OUTDIR}/ld_decay_${CHR}.tsv and ld_summary.txt"
echo "Finished: $(date)"
