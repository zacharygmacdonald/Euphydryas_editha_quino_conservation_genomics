#!/usr/bin/env bash
# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# biallelic_snp_set_and_ld_pruning.sh. Builds the filtered Quino SNP set (biallelic SNPs, missingness < 0.25, minor allele count >= 2) from the masked all-sites call set, one autosome at a time, then concatenates the autosomes, converts them to PLINK binary, and prunes for linkage disequilibrium with PLINK (--indep-pairwise 50 5 0.2).
#
# Inputs:  $OUT_DIR/masked/<chr>.quino_masked.vcf.gz (+.tbi) and $OUT_DIR/masked/stats/<chr>.sites.tsv (from genotype_and_site_filters.sh), $KEEP (default <repo>/inputs/sample_list_quino.txt), <repo>/inputs/chromosomes.txt
# Outputs: $OUT_DIR/variants/chroms/<chr>.snps.vcf.gz (+.tbi) and <chr>.counts.tsv (per autosome); $OUT_DIR/variants/quino_snps_filtered.vcf.gz (+.tbi); $OUT_DIR/variants/quino_snps_filtered.{bed,bim,fam,log} (PLINK, all SNPs); $OUT_DIR/variants/quino_snps_filtered.prune.{in,out} (pruning lists); $OUT_DIR/variants/quino_snps_ldpruned.{bed,bim,fam,log} (PLINK, pruned); $OUT_DIR/variants/quino_snps_ldpruned.vcf.gz (+.tbi, VCF, pruned)
# Usage:   bash biallelic_snp_set_and_ld_pruning.sh [chromosome | combine]   (with no argument, every autosome in inputs/chromosomes.txt in turn, chrZ skipped, then combine)

# Input. Diversity, differentiation, and structure should rest on identical
# genotypes. genotype_and_site_filters.sh already applied every genotype mask
# (depth bounds, GQ, non-SNP alleles) and every site filter (QUAL >= 30 on
# variant records after masking, one record per position, excess
# heterozygosity), within Quino only, and trimmed ALT alleles no Quino
# individual carries. Only the frequency-dependent filters are left for here.
# The biallelic filter (-M2) must follow Quino ALT trimming, which this order
# ensures.
#
# Site filters, per autosome (one autosome per run, named as the argument)
#   1. Biallelic SNPs: exactly one ALT (-m2 -M2 -v snps). Sites with two
#      ALTs in Quino are dropped; invariant records are not variants.
#      Samples are put in keep-list order, identical on every autosome.
#   2. AC, AN, MAF, and F_MISSING are recomputed from the masked Quino
#      genotypes, in the same command.
#   3. F_MISSING < 0.25 and minor allele count >= 2 (AC >= 2 and
#      AN - AC >= 2, from called genotypes), in a separate later command.
#      Under a MAF threshold, whether a singleton survived would depend on
#      how many individuals were called at the site. A count threshold drops
#      every singleton regardless. It is tested on the integers AC and AN,
#      so no floating-point tag is involved.
#
# Combine ("combine" as the argument, run once after every autosome)
#   Concatenates the autosomes in assembly order, converts to PLINK binary,
#   and prunes with --indep-pairwise 50 5 0.2 (50 SNP window, 5 SNP step,
#   r2 0.2). Structure, PCA, and kinship assume roughly independent markers
#   and use the pruned set; FST, windowed statistics, and genetic distance
#   use every marker. The pruned set is written both as PLINK binary and as
#   VCF, selected by position from the full VCF, so the two cannot drift
#   apart.
#   --keep-allele-order keeps REF as the PLINK reference allele. Variant IDs
#   are CHROM:POS (genotype_and_site_filters.sh leaves one record per
#   position, so they are unique). plink --vcf rejects half-missing genotypes
#   by default; genotype_and_site_filters.sh writes none, so one appearing
#   stops the step.
#
# Failure. bcftools 1.22 can report a read error and exit 0, so bcftools
# stderr is captured and any message stops the run. Outputs go to a
# temporary directory and are moved into place only after the counts from
# each stage agree.
#
# Settings can be overridden from the environment: KEEP, NAUTO, and EXPECT.
# The defaults are the values used for the published results.


set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT_DIR="${OUT_DIR:-${REPO}/results}"
CHROMS="${REPO}/inputs/chromosomes.txt"
KEEP="${KEEP:-${REPO}/inputs/sample_list_quino.txt}"
MASK_DIR="${OUT_DIR}/masked"
VAR_DIR="${OUT_DIR}/variants"
NAUTO="${NAUTO:-30}"
EXPECT="${EXPECT:-59}"

MAXMISS=0.25   # site dropped if missing in 25% or more of individuals
MINMAC=2       # minor allele count; drops every singleton
PRUNE_WIN=50   # SNPs per pruning window
PRUNE_STEP=5   # SNPs per window step
PRUNE_R2=0.2   # r2 threshold

# With no argument, process every autosome in the list in turn, stopping at
# the first failure, then combine. "combine" as the argument runs only the
# combining step; any other argument names one autosome.
if [[ $# -eq 0 ]]; then
    [[ -s "${CHROMS}" ]] || { echo "ERROR: missing ${CHROMS}"; exit 1; }
    for C in $(awk '{sub(/\r$/, "")} NF && $1 != "chrZ" {print $1}' "${CHROMS}"); do
        bash "${BASH_SOURCE[0]}" "${C}" || { echo "ERROR: ${C} failed"; exit 1; }
    done
    bash "${BASH_SOURCE[0]}" combine || { echo "ERROR: combine failed"; exit 1; }
    exit 0
fi
if [[ "$1" == "combine" ]]; then
    MODE=combine
else
    MODE=chrom
    CHRNAME="$1"
fi

echo "Started: $(date)"

for T in bcftools plink; do
    command -v "${T}" > /dev/null 2>&1 || { echo "ERROR: ${T} not on PATH"; exit 1; }
done
for F in "${CHROMS}" "${KEEP}"; do
    [[ -s "$F" ]] || { echo "ERROR: missing $F"; exit 1; }
done
NKEEP=$(wc -l < "${KEEP}")
[[ "${NKEEP}" -eq "${EXPECT}" ]] || { echo "ERROR: ${KEEP} has ${NKEEP} names, expected ${EXPECT}"; exit 1; }

mkdir -p "${VAR_DIR}/chroms"
WORK=$(mktemp -d "${VAR_DIR}/.work.XXXXXX")
trap 'rm -rf "${WORK}"' EXIT

awk '{sub(/\r$/, "")} NF && $1 != "chrZ" {print $1 "\t" $2}' "${CHROMS}" > "${WORK}/autosomes.tsv"

# Runs a command with its stderr captured; any message, or a nonzero exit,
# stops the script.
run () {
    local LABEL=$1; shift
    if ! "$@" 2> "${WORK}/err.${LABEL}"; then
        echo "ERROR: ${LABEL} failed:"; cat "${WORK}/err.${LABEL}"; exit 1
    fi
    if [[ -s "${WORK}/err.${LABEL}" ]]; then
        echo "ERROR: ${LABEL} reported:"; cat "${WORK}/err.${LABEL}"; exit 1
    fi
}

# Sample names of a VCF, checked against the keep list. (bcftools query -l
# ignores -o, so its output is redirected.)
check_samples () {
    if ! bcftools query -l "$1" > "${WORK}/samples.txt" 2> "${WORK}/err.samples" || [[ -s "${WORK}/err.samples" ]]; then
        echo "ERROR: could not read samples from $1:"; cat "${WORK}/err.samples"; exit 1
    fi
    diff <(sort "${WORK}/samples.txt") <(sort "${KEEP}") > /dev/null || {
        echo "ERROR: samples in $1 do not match ${KEEP}"; exit 1; }
}

# One autosome

if [[ "${MODE}" == "chrom" ]]; then
    [[ "${CHRNAME}" != "chrZ" ]] || { echo "ERROR: chrZ is not genotyped"; exit 1; }
    grep -q -P "^${CHRNAME}\t" "${WORK}/autosomes.tsv" || { echo "ERROR: ${CHRNAME} not in ${CHROMS}"; exit 1; }

    IN="${MASK_DIR}/${CHRNAME}.quino_masked.vcf.gz"
    SSTATS="${MASK_DIR}/stats/${CHRNAME}.sites.tsv"
    [[ -s "${IN}" && -s "${IN}.tbi" ]] || { echo "ERROR: missing ${IN} or its index"; exit 1; }
    [[ -s "${SSTATS}" ]] || { echo "ERROR: missing ${SSTATS}"; exit 1; }
    echo "Autosome: ${CHRNAME}"

    check_samples "${IN}"

    # Steps 1 and 2: biallelic SNPs, tags recomputed from the masked genotypes.
    # -S puts samples in keep-list order, so every autosome has the same order
    # and the files can be concatenated.
    set +e
    bcftools view -S "${KEEP}" -m2 -M2 -v snps -Ou "${IN}" 2> "${WORK}/err.select" \
    | bcftools +fill-tags - -Ob -o "${WORK}/biallelic.bcf" -- -t AN,AC,MAF,F_MISSING 2> "${WORK}/err.tags"
    PS=("${PIPESTATUS[@]}")
    set -e
    for E in select tags; do
        [[ -s "${WORK}/err.${E}" ]] && { echo "ERROR: ${E} reported:"; cat "${WORK}/err.${E}"; exit 1; }
    done
    [[ "${PS[0]}" -eq 0 && "${PS[1]}" -eq 0 ]] || { echo "ERROR: selection exited ${PS[*]}"; exit 1; }
    run index1 bcftools index -c "${WORK}/biallelic.bcf"

    # Frequency filters, kept as a separate command from the selection above
    run filter bcftools view \
        -i "INFO/F_MISSING<${MAXMISS} && INFO/AC>=${MINMAC} && INFO/AN-INFO/AC>=${MINMAC}" \
        -Oz -o "${WORK}/snps.vcf.gz" "${WORK}/biallelic.bcf"
    run index2 bcftools index -t "${WORK}/snps.vcf.gz"

    # Record and variant counts in, from the index and from the site table
    # written by genotype_and_site_filters.sh
    NIN=$(bcftools index -n "${IN}")
    NVAR=$(awk -F'\t' '$1 == "variant_out" {print $2}' "${SSTATS}")
    [[ "$(awk -F'\t' '$1 == "records_out" {print $2}' "${SSTATS}")" == "${NIN}" && -n "${NVAR}" ]] || {
        echo "ERROR: ${SSTATS} does not describe ${IN}"; exit 1; }
    NBI=$(bcftools index -n "${WORK}/biallelic.bcf")
    NPASS=$(bcftools index -n "${WORK}/snps.vcf.gz")
    printf "chrom\trecords_in\tvariant_in\tbiallelic_snps\tpass_missing_mac\n%s\t%d\t%d\t%d\t%d\n" \
        "${CHRNAME}" "${NIN}" "${NVAR}" "${NBI}" "${NPASS}" > "${WORK}/counts.tsv"
    [[ "${NPASS}" -le "${NBI}" && "${NBI}" -le "${NVAR}" ]] || { echo "ERROR: counts do not nest"; cat "${WORK}/counts.tsv"; exit 1; }

    # All checks passed: move into place, old index first
    O="${VAR_DIR}/chroms/${CHRNAME}.snps.vcf.gz"
    rm -f "${O}.tbi"
    mv "${WORK}/snps.vcf.gz" "${O}"
    mv "${WORK}/snps.vcf.gz.tbi" "${O}.tbi"
    mv "${WORK}/counts.tsv" "${VAR_DIR}/chroms/${CHRNAME}.counts.tsv"

    echo
    column -t "${VAR_DIR}/chroms/${CHRNAME}.counts.tsv"
    echo "Wrote ${O}"
    echo "Finished: $(date)"
    exit 0
fi

# combine: concatenate, convert, prune

NA=$(wc -l < "${WORK}/autosomes.tsv")
[[ "${NA}" -eq "${NAUTO}" ]] || { echo "ERROR: ${NA} autosomes in ${CHROMS}, expected ${NAUTO}"; exit 1; }
: > "${WORK}/filelist.txt"
SUM=0
while read -r C S; do
    F="${VAR_DIR}/chroms/${C}.snps.vcf.gz"
    [[ -s "${F}" && -s "${F}.tbi" && -s "${VAR_DIR}/chroms/${C}.counts.tsv" ]] || {
        echo "ERROR: missing output for ${C}; has every autosome been processed?"; exit 1; }
    N=$(awk -F'\t' 'NR==2 {print $5}' "${VAR_DIR}/chroms/${C}.counts.tsv")
    SUM=$((SUM + N))
    echo "${F}" >> "${WORK}/filelist.txt"
done < "${WORK}/autosomes.tsv"
echo "autosomes: ${NA}, SNPs from the per-autosome counts: ${SUM}"

# bcftools concat always prints two kinds of progress line to stderr; they
# are removed, and anything else stops the script.
bcftools concat -f "${WORK}/filelist.txt" -Oz -o "${WORK}/quino_snps_filtered.vcf.gz" 2> "${WORK}/err.concat" \
    || { echo "ERROR: concat failed:"; cat "${WORK}/err.concat"; exit 1; }
grep -vE '^Checking the headers and starting positions of [0-9]+ files$|^Concatenating .*'$'\t''[0-9.]+ seconds$' \
    "${WORK}/err.concat" > "${WORK}/err.concat.other" || true
[[ -s "${WORK}/err.concat.other" ]] && { echo "ERROR: concat reported:"; cat "${WORK}/err.concat.other"; exit 1; }
run index bcftools index -t "${WORK}/quino_snps_filtered.vcf.gz"
NSNP=$(bcftools index -n "${WORK}/quino_snps_filtered.vcf.gz")
[[ "${NSNP}" -eq "${SUM}" ]] || { echo "ERROR: ${NSNP} SNPs after concatenation, expected ${SUM}"; exit 1; }
[[ "${NSNP}" -gt 0 ]] || { echo "ERROR: no SNPs"; exit 1; }
check_samples "${WORK}/quino_snps_filtered.vcf.gz"

echo
echo "converting to PLINK binary"
cd "${WORK}"
# plink writes progress to stdout and its own .log; a nonzero exit is its failure signal
plink --vcf quino_snps_filtered.vcf.gz --double-id --allow-extra-chr --keep-allele-order \
      --set-missing-var-ids @:# --make-bed --out quino_snps_filtered > plink_convert.txt 2>&1 \
    || { echo "ERROR: plink conversion failed:"; tail -20 plink_convert.txt; exit 1; }
[[ $(wc -l < quino_snps_filtered.bim) -eq "${NSNP}" ]] || { echo "ERROR: $(wc -l < quino_snps_filtered.bim) variants in PLINK, expected ${NSNP}"; exit 1; }
[[ $(wc -l < quino_snps_filtered.fam) -eq "${NKEEP}" ]] || { echo "ERROR: $(wc -l < quino_snps_filtered.fam) individuals in PLINK, expected ${NKEEP}"; exit 1; }
NDUPID=$(cut -f2 quino_snps_filtered.bim | sort | uniq -d | wc -l)
[[ "${NDUPID}" -eq 0 ]] || { echo "ERROR: ${NDUPID} duplicate variant IDs"; exit 1; }

echo "pruning, window ${PRUNE_WIN} step ${PRUNE_STEP} r2 ${PRUNE_R2}"
plink --bfile quino_snps_filtered --allow-extra-chr --indep-pairwise "${PRUNE_WIN}" "${PRUNE_STEP}" "${PRUNE_R2}" \
      --out quino_snps_filtered > plink_prune.txt 2>&1 \
    || { echo "ERROR: plink pruning failed:"; tail -20 plink_prune.txt; exit 1; }
[[ -s quino_snps_filtered.prune.in ]] || { echo "ERROR: no variants retained by pruning"; exit 1; }
NIN=$(wc -l < quino_snps_filtered.prune.in); NOUT=$(wc -l < quino_snps_filtered.prune.out)
[[ $((NIN + NOUT)) -eq "${NSNP}" ]] || { echo "ERROR: prune.in + prune.out = $((NIN + NOUT)), expected ${NSNP}"; exit 1; }

plink --bfile quino_snps_filtered --allow-extra-chr --keep-allele-order --extract quino_snps_filtered.prune.in \
      --make-bed --out quino_snps_ldpruned > plink_extract.txt 2>&1 \
    || { echo "ERROR: plink extraction failed:"; tail -20 plink_extract.txt; exit 1; }
[[ $(wc -l < quino_snps_ldpruned.bim) -eq "${NIN}" ]] || { echo "ERROR: pruned PLINK set has $(wc -l < quino_snps_ldpruned.bim) variants, expected ${NIN}"; exit 1; }

# Pruned VCF, selected by position from the full VCF. IDs are CHROM:POS;
# the accession itself contains no colon, so the last colon splits them.
awk '{i = match($0, /:[0-9]+$/); print substr($0, 1, i - 1) "\t" substr($0, i + 1)}' quino_snps_filtered.prune.in \
    | sort -k1,1 -k2,2n > prune_in.tsv
run pruned_vcf bcftools view -T prune_in.tsv -Oz -o quino_snps_ldpruned.vcf.gz quino_snps_filtered.vcf.gz
run pruned_index bcftools index -t quino_snps_ldpruned.vcf.gz
[[ $(bcftools index -n quino_snps_ldpruned.vcf.gz) -eq "${NIN}" ]] || {
    echo "ERROR: pruned VCF has $(bcftools index -n quino_snps_ldpruned.vcf.gz) SNPs, expected ${NIN}"; exit 1; }
cd - > /dev/null

# All checks passed: move into place, indexes after their files
rm -f "${VAR_DIR}/quino_snps_filtered.vcf.gz.tbi" "${VAR_DIR}/quino_snps_ldpruned.vcf.gz.tbi"
for F in quino_snps_filtered.vcf.gz quino_snps_filtered.vcf.gz.tbi quino_snps_filtered.bed quino_snps_filtered.bim quino_snps_filtered.fam quino_snps_filtered.log \
         quino_snps_filtered.prune.in quino_snps_filtered.prune.out quino_snps_ldpruned.bed quino_snps_ldpruned.bim quino_snps_ldpruned.fam quino_snps_ldpruned.log \
         quino_snps_ldpruned.vcf.gz quino_snps_ldpruned.vcf.gz.tbi; do
    mv "${WORK}/${F}" "${VAR_DIR}/${F}"
done

echo
echo "SNPs (MAC >= ${MINMAC}, missing < ${MAXMISS}): ${NSNP}"
echo "after pruning:                            ${NIN}"
echo "individuals:                              ${NKEEP}"
echo "Wrote ${VAR_DIR}/quino_snps_filtered.vcf.gz, quino_snps_filtered.{bed,bim,fam}, quino_snps_filtered.prune.{in,out},"
echo "      quino_snps_ldpruned.{bed,bim,fam}, quino_snps_ldpruned.vcf.gz"
echo "Finished: $(date)"
