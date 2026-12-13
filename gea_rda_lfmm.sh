#!/usr/bin/env bash
# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# gea_rda_lfmm.sh. Builds the two genotype sets the genotype-environment association needs from the filtered SNP set, using plink, and then runs gea_rda_lfmm.R (RDA and LFMM2) on them.
#
# Inputs:  $VCF (the filtered SNP set), $KEEP (individuals to analyze, default inputs/sample_list_quino.txt), $METADATA (sample coordinates), $CLIMATE_DIR/climatena_300m_reduced.tif (present-day predictors), gea_rda_lfmm.R in the repository folder
# Outputs: $OUT_DIR/$GEA_RUN/ (GEA_RUN defaults to GEA): quino_gea.{bed,bim,fam}, quino_gea_pruned.{bed,bim,fam}, and everything gea_rda_lfmm.R writes (quino_gea.rds, quino_rda_unconditioned.rds, quino_rda_conditioned.rds, quino_rda_outliers.csv, quino_shared_loci.txt, genotype_pcs.rds, environment_extracted.csv, and the optional quino_lfmm_by_predictor.csv, quino_lfmm_by_predictor_hits.txt, quino_lfmm_by_predictor.rds, quino_lfmm_unconditioned.csv, quino_lfmm_k_sweep.csv, and quino_rda_county.rds)
# Usage:   GEA_RUN=GEA bash gea_rda_lfmm.sh
#
# The reasoning is documented at the top of gea_rda_lfmm.R.
#
# Two sets are built from the variant set:
#   full    MAF >= 0.05 and no more than 10% missing per locus. LFMM2 tests
#           each locus individually and runs on this set.
#   pruned  the same set, LD pruned, for the RDA and for the genotype PCs
#           that condition it.
#
# The pruning window is the same as in biallelic_snp_set_and_ld_pruning.sh,
# 50 markers with a step of 5 and r2 0.2, so the two pruned sets are built by
# the same rule.
#
# The run name GEA_RUN chooses the output folder, so the same script can be run
# several ways side by side. Settings can be overridden from the environment:
# KEEP, MAF, GENO, WINDOW, STEP, R2, THREADS, and the R script's own N_PC,
# THIN_BP, RDA_SD, LFMM_FDR, N_PERM, LFMM_BLOCK, RUN_LFMM, LFMM_BY_PREDICTOR,
# LFMM_UNCOND, RDA_COUNTY, LFMM_K_SWEEP, and SEED.

set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DATA_DIR="${DATA_DIR:-${REPO}/data}"
OUT_DIR="${OUT_DIR:-${REPO}/results}"
VCF="${VCF:-${DATA_DIR}/quino_snps_filtered.vcf.gz}"
METADATA="${METADATA:-${DATA_DIR}/sample_metadata.csv}"
CLIMATE_DIR="${CLIMATE_DIR:-${DATA_DIR}/climate}"
KEEP="${KEEP:-${REPO}/inputs/sample_list_quino.txt}"
GEA_RUN="${GEA_RUN:-GEA}"
RUN_DIR="${OUT_DIR}/${GEA_RUN}"
GEA_R="${REPO}/gea_rda_lfmm.R"
PRESENT_TIF="${CLIMATE_DIR}/climatena_300m_reduced.tif"

MAF="${MAF:-0.05}"
GENO="${GENO:-0.1}"
WINDOW="${WINDOW:-50}"
STEP="${STEP:-5}"
R2="${R2:-0.2}"
THREADS="${THREADS:-8}"


for T in plink Rscript; do
    command -v "${T}" > /dev/null 2>&1 || { echo "ERROR: ${T} not on PATH"; exit 1; }
done
for F in "${VCF}" "${KEEP}" "${METADATA}" "${GEA_R}"; do
    [[ -s "${F}" ]] || { echo "ERROR: missing ${F}"; exit 1; }
done
[[ -s "${PRESENT_TIF}" ]] || { echo "ERROR: missing the predictor stack ${PRESENT_TIF}"; exit 1; }

mkdir -p "${RUN_DIR}"
WORK=$(mktemp -d "${RUN_DIR}/.work.XXXXXX")
trap 'rm -rf "${WORK}"' EXIT
FULL="${WORK}/quino_gea"
PRUNED="${WORK}/quino_gea_pruned"

# The VCF holds all Quino individuals, so a smaller KEEP list has to be
# applied here, before the filters. It cannot be left to the R script: MAF
# and the missingness threshold are properties of the set of individuals
# being analyzed, and applying them to all individuals and then dropping some
# afterwards would select loci on a sample that is not the one tested. A
# Riverside-only run must be filtered on Riverside individuals.
# plink wants a family and an individual ID. The fileset is built with
# --double-id, which sets both to the sample name, so the keep list is doubled
# into two columns to match rather than asking the caller to supply that form.
awk 'NF { print $1, $1 }' "${KEEP}" > "${WORK}/keep.plink"
[[ -s "${WORK}/keep.plink" ]] || { echo "ERROR: keep list ${KEEP} is empty"; exit 1; }

echo
echo "building the association set: MAF >= ${MAF}, at most $(awk -v g="${GENO}" 'BEGIN{printf "%.0f", g * 100}')% missing per locus"
echo "  restricted to $(wc -l < "${WORK}/keep.plink") individuals from $(basename "${KEEP}")"
plink --vcf "${VCF}" --double-id --allow-extra-chr --keep-allele-order \
      --keep "${WORK}/keep.plink" \
      --set-missing-var-ids @:# --maf "${MAF}" --geno "${GENO}" \
      --make-bed --out "${FULL}" --threads "${THREADS}" > "${WORK}/plink_full.log" 2>&1 \
  || { echo "ERROR: plink failed building the association set:"; tail -15 "${WORK}/plink_full.log"; exit 1; }
NFULL=$(wc -l < "${FULL}.bim")
NIND=$(wc -l < "${FULL}.fam")
echo "  ${NFULL} loci, ${NIND} individuals"
[[ "${NFULL}" -gt 1000 ]] || { echo "ERROR: only ${NFULL} loci survived the filters"; exit 1; }
[[ "${NIND}" -eq "$(wc -l < "${KEEP}")" ]] || { echo "ERROR: ${NIND} individuals, keep list has $(wc -l < "${KEEP}")"; exit 1; }

echo "pruning, window ${WINDOW} step ${STEP} r2 ${R2}"
plink --bfile "${FULL}" --allow-extra-chr --indep-pairwise "${WINDOW}" "${STEP}" "${R2}" \
      --out "${WORK}/prune" --threads "${THREADS}" > "${WORK}/plink_prune.log" 2>&1 \
  || { echo "ERROR: plink pruning failed:"; tail -15 "${WORK}/plink_prune.log"; exit 1; }
plink --bfile "${FULL}" --allow-extra-chr --keep-allele-order --extract "${WORK}/prune.prune.in" \
      --make-bed --out "${PRUNED}" --threads "${THREADS}" > "${WORK}/plink_extract.log" 2>&1 \
  || { echo "ERROR: plink extraction failed:"; tail -15 "${WORK}/plink_extract.log"; exit 1; }
NPRUNED=$(wc -l < "${PRUNED}.bim")
echo "  ${NPRUNED} loci after pruning"
[[ "${NPRUNED}" -gt 100 ]] || { echo "ERROR: only ${NPRUNED} loci after pruning"; exit 1; }

echo
echo "running the association analysis"
# The R script is handed the temporary filesets and writes into the temporary
# folder; everything is moved into ${RUN_DIR} only after all checks pass, so a
# failed run cannot leave a partial set of outputs beside a good one.
Rscript "${GEA_R}" "${FULL}" "${PRUNED}" "${METADATA}" "${KEEP}" "${WORK}/out" "${PRESENT_TIF}" 2>&1 \
  || { echo "ERROR: gea_rda_lfmm.R failed"; exit 1; }

for F in quino_gea.rds quino_rda_outliers.csv genotype_pcs.rds environment_extracted.csv; do
    [[ -s "${WORK}/out/${F}" ]] || { echo "ERROR: ${F} was not written"; exit 1; }
done
# An empty overlap between the two methods is a real result, not a failure,
# so this file must exist but may hold nothing.
[[ -e "${WORK}/out/quino_shared_loci.txt" ]] || { echo "ERROR: quino_shared_loci.txt was not written"; exit 1; }
echo "loci detected by both methods: $(wc -l < "${WORK}/out/quino_shared_loci.txt")"

for F in "${WORK}"/out/*; do mv "${F}" "${RUN_DIR}/"; done
for E in bed bim fam; do cp "${FULL}.${E}" "${RUN_DIR}/quino_gea.${E}"; cp "${PRUNED}.${E}" "${RUN_DIR}/quino_gea_pruned.${E}"; done

echo
echo "Wrote ${RUN_DIR}"
