#!/usr/bin/env bash
# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize and format this script.

# ============================================================
#  biallelic_snp_set_and_ld_pruning.sh. Quino variant set and its LD-pruned subset, from the masked
# all-sites call set (genotype_and_site_filters.sh).
# WHY FROM genotype_and_site_filters.sh. Diversity, differentiation, and structure should rest on
# identical genotypes. genotype_and_site_filters.sh already applied every genotype mask (depth
# bounds, GQ, non-SNP alleles) and every site filter (QUAL >= 30 on
# variant records after masking, one record per position, excess
# heterozygosity), within Quino only, and trimmed ALT alleles no Quino
# individual carries. Only the frequency-dependent filters are left for here.
# Reading the raw 311-sample file instead would put -M2 before any Quino
# trimming, which is the wrong order.
# SITE FILTERS, per autosome (MODE=chrom, one array task each)
#   1. Biallelic SNPs: exactly one ALT (-m2 -M2 -v snps). Sites with two
#      ALTs in Quino are dropped; invariant records are not variants.
#      Samples are put in keep-list order, identical on every autosome.
#   2. AC, AN, MAF, and F_MISSING are recomputed from the masked Quino
#      genotypes, in the same command.
#   3. F_MISSING < 0.25 and minor allele count >= 2 (AC >= 2 and
#      AN - AC >= 2, from called genotypes), in a SEPARATE later command.
#      A MAF threshold of 0.01 was used before. With 59 individuals it kept a
#      singleton only where 45 to 50 individuals were called (AN <= 100), so
#      whether a singleton survived depended on missingness. A count
#      threshold drops every singleton regardless. It is tested on the
#      integers AC and AN, so no floating-point tag is involved.
# COMBINE (MODE=combine, run once after every task)
#   Concatenates the autosomes in assembly order, converts to PLINK binary,
#   and prunes with --indep-pairwise 50 5 0.2 (50 SNP window, 5 SNP step,
#   r2 0.2). Structure, PCA, and kinship assume roughly
#   independent markers and use the pruned set; FST, windowed statistics,
#   and genetic distance use every marker. The pruned set is written both as
#   PLINK binary and as VCF, selected by position from the full VCF, so the
#   two cannot drift apart.
#   --keep-allele-order keeps REF as the PLINK reference allele. Variant IDs
#   are CHROM:POS (genotype_and_site_filters.sh leaves one record per position, so they are unique).
#   plink --vcf rejects half-missing genotypes by default; genotype_and_site_filters.sh writes none,
#   so one appearing stops the step.
# FAILURE. bcftools 1.22 can report a read error and exit 0 (found in depth_bounds_per_individual.sh),
# so bcftools stderr is captured and any message stops the task. Outputs go
# to a temporary directory and are moved into place only after the counts
# from each stage agree.
# OUTDIR, CHRNAME, CHROMS, NAUTO, EXPECT) so the same script runs on mock
# data and a subset of it. The defaults are the
# production values.
# OUTPUTS
#   outputs/variants/chroms/<chr>.snps.vcf.gz (+.tbi)     per autosome
#   outputs/variants/chroms/<chr>.counts.tsv               per autosome
#   outputs/variants/quino_variants.vcf.gz (+.tbi)        all autosomes
#   outputs/variants/quino.{bed,bim,fam}                   PLINK, all SNPs
#   outputs/variants/quino.prune.{in,out}                  pruning lists
#   outputs/variants/quino_pruned.{bed,bim,fam}            PLINK, pruned
#   outputs/variants/quino_pruned.vcf.gz (+.tbi)          VCF, pruned
# ============================================================


set -euo pipefail
BASE="${BASE:-..}"   # project root; override with BASE=/path
CHROMS="${CHROMS:-${BASE}/all_sites/chromosomes.txt}"
KEEP="${KEEP:-${BASE}/outputs/quino_keep.txt}"
MASKED="${MASKED:-${BASE}/outputs/masked}"
OUTDIR="${OUTDIR:-${BASE}/outputs/variants}"
MODE="${MODE:-chrom}"
NAUTO="${NAUTO:-30}"
EXPECT="${EXPECT:-59}"

MAXMISS=0.25   # site dropped if missing in 25% or more of individuals
MINMAC=2       # minor allele count; drops every singleton
PRUNE_WIN=50   # SNPs per pruning window
PRUNE_STEP=5   # SNPs per window step
PRUNE_R2=0.2   # r2 threshold

echo "Started: $(date)"
echo "Host:    $(hostname)"

for T in bcftools plink; do
    command -v "${T}" > /dev/null 2>&1 || { echo "ERROR: ${T} not on PATH"; exit 1; }
done
for F in "${CHROMS}" "${KEEP}"; do
    [[ -s "$F" ]] || { echo "ERROR: missing $F"; exit 1; }
done
NKEEP=$(wc -l < "${KEEP}")
[[ "${NKEEP}" -eq "${EXPECT}" ]] || { echo "ERROR: ${KEEP} has ${NKEEP} names, expected ${EXPECT}"; exit 1; }

mkdir -p "${OUTDIR}/chroms"
WORK=$(mktemp -d "${OUTDIR}/.work.XXXXXX")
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

# ============================================================
# MODE=chrom: one autosome
# ============================================================

if [[ "${MODE}" == "chrom" ]]; then
    if [[ -z "${CHRNAME:-}" ]]; then
        TASK="${SLURM_ARRAY_TASK_ID:?ERROR: no SLURM_ARRAY_TASK_ID and no CHRNAME}"
        CHRNAME=$(awk -v t="${TASK}" 'NR == t {print $1}' "${WORK}/autosomes.tsv")
        [[ -n "${CHRNAME}" ]] || { echo "ERROR: no autosome number ${TASK} in ${CHROMS}"; exit 1; }
    fi
    [[ "${CHRNAME}" != "chrZ" ]] || { echo "ERROR: chrZ is not genotyped"; exit 1; }
    grep -q -P "^${CHRNAME}\t" "${WORK}/autosomes.tsv" || { echo "ERROR: ${CHRNAME} not in ${CHROMS}"; exit 1; }

    IN="${MASKED}/${CHRNAME}.quino_masked.vcf.gz"
    SSTATS="${MASKED}/stats/${CHRNAME}.sites.tsv"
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

    # Record and variant counts in, from the index and from genotype_and_site_filters.sh's own table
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
    O="${OUTDIR}/chroms/${CHRNAME}.snps.vcf.gz"
    rm -f "${O}.tbi"
    mv "${WORK}/snps.vcf.gz" "${O}"
    mv "${WORK}/snps.vcf.gz.tbi" "${O}.tbi"
    mv "${WORK}/counts.tsv" "${OUTDIR}/chroms/${CHRNAME}.counts.tsv"

    echo
    column -t "${OUTDIR}/chroms/${CHRNAME}.counts.tsv"
    echo "Wrote ${O}"
    echo "Finished: $(date)"
    exit 0
fi

[[ "${MODE}" == "combine" ]] || { echo "ERROR: MODE must be chrom or combine"; exit 1; }

# ============================================================
# MODE=combine: concatenate, convert, prune
# ============================================================

NA=$(wc -l < "${WORK}/autosomes.tsv")
[[ "${NA}" -eq "${NAUTO}" ]] || { echo "ERROR: ${NA} autosomes in ${CHROMS}, expected ${NAUTO}"; exit 1; }
: > "${WORK}/filelist.txt"
SUM=0
while read -r C S; do
    F="${OUTDIR}/chroms/${C}.snps.vcf.gz"
    [[ -s "${F}" && -s "${F}.tbi" && -s "${OUTDIR}/chroms/${C}.counts.tsv" ]] || {
        echo "ERROR: missing output for ${C}; has every array task finished?"; exit 1; }
    N=$(awk -F'\t' 'NR==2 {print $5}' "${OUTDIR}/chroms/${C}.counts.tsv")
    SUM=$((SUM + N))
    echo "${F}" >> "${WORK}/filelist.txt"
done < "${WORK}/autosomes.tsv"
echo "autosomes: ${NA}, SNPs from the per-autosome counts: ${SUM}"

# bcftools concat always prints two kinds of progress line to stderr; they
# are removed, and anything else stops the script.
bcftools concat -f "${WORK}/filelist.txt" -Oz -o "${WORK}/quino_variants.vcf.gz" 2> "${WORK}/err.concat" \
    || { echo "ERROR: concat failed:"; cat "${WORK}/err.concat"; exit 1; }
grep -vE '^Checking the headers and starting positions of [0-9]+ files$|^Concatenating .*'$'\t''[0-9.]+ seconds$' \
    "${WORK}/err.concat" > "${WORK}/err.concat.other" || true
[[ -s "${WORK}/err.concat.other" ]] && { echo "ERROR: concat reported:"; cat "${WORK}/err.concat.other"; exit 1; }
run index bcftools index -t "${WORK}/quino_variants.vcf.gz"
NSNP=$(bcftools index -n "${WORK}/quino_variants.vcf.gz")
[[ "${NSNP}" -eq "${SUM}" ]] || { echo "ERROR: ${NSNP} SNPs after concatenation, expected ${SUM}"; exit 1; }
[[ "${NSNP}" -gt 0 ]] || { echo "ERROR: no SNPs"; exit 1; }
check_samples "${WORK}/quino_variants.vcf.gz"

echo
echo "converting to PLINK binary"
cd "${WORK}"
# plink writes progress to stdout and its own.log; a nonzero exit is its failure signal
plink --vcf quino_variants.vcf.gz --double-id --allow-extra-chr --keep-allele-order \
      --set-missing-var-ids @:# --make-bed --out quino > plink_convert.txt 2>&1 \
    || { echo "ERROR: plink conversion failed:"; tail -20 plink_convert.txt; exit 1; }
[[ $(wc -l < quino.bim) -eq "${NSNP}" ]] || { echo "ERROR: $(wc -l < quino.bim) variants in PLINK, expected ${NSNP}"; exit 1; }
[[ $(wc -l < quino.fam) -eq "${NKEEP}" ]] || { echo "ERROR: $(wc -l < quino.fam) individuals in PLINK, expected ${NKEEP}"; exit 1; }
NDUPID=$(cut -f2 quino.bim | sort | uniq -d | wc -l)
[[ "${NDUPID}" -eq 0 ]] || { echo "ERROR: ${NDUPID} duplicate variant IDs"; exit 1; }

echo "pruning, window ${PRUNE_WIN} step ${PRUNE_STEP} r2 ${PRUNE_R2}"
plink --bfile quino --allow-extra-chr --indep-pairwise "${PRUNE_WIN}" "${PRUNE_STEP}" "${PRUNE_R2}" \
      --out quino > plink_prune.txt 2>&1 \
    || { echo "ERROR: plink pruning failed:"; tail -20 plink_prune.txt; exit 1; }
[[ -s quino.prune.in ]] || { echo "ERROR: no variants retained by pruning"; exit 1; }
NIN=$(wc -l < quino.prune.in); NOUT=$(wc -l < quino.prune.out)
[[ $((NIN + NOUT)) -eq "${NSNP}" ]] || { echo "ERROR: prune.in + prune.out = $((NIN + NOUT)), expected ${NSNP}"; exit 1; }

plink --bfile quino --allow-extra-chr --keep-allele-order --extract quino.prune.in \
      --make-bed --out quino_pruned > plink_extract.txt 2>&1 \
    || { echo "ERROR: plink extraction failed:"; tail -20 plink_extract.txt; exit 1; }
[[ $(wc -l < quino_pruned.bim) -eq "${NIN}" ]] || { echo "ERROR: pruned PLINK set has $(wc -l < quino_pruned.bim) variants, expected ${NIN}"; exit 1; }

# Pruned VCF, selected by position from the full VCF. IDs are CHROM:POS;
# the accession itself contains no colon, so the last colon splits them.
awk '{i = match($0, /:[0-9]+$/); print substr($0, 1, i - 1) "\t" substr($0, i + 1)}' quino.prune.in \
    | sort -k1,1 -k2,2n > prune_in.tsv
run pruned_vcf bcftools view -T prune_in.tsv -Oz -o quino_pruned.vcf.gz quino_variants.vcf.gz
run pruned_index bcftools index -t quino_pruned.vcf.gz
[[ $(bcftools index -n quino_pruned.vcf.gz) -eq "${NIN}" ]] || {
    echo "ERROR: pruned VCF has $(bcftools index -n quino_pruned.vcf.gz) SNPs, expected ${NIN}"; exit 1; }
cd - > /dev/null

# All checks passed: move into place, indexes after their files
rm -f "${OUTDIR}/quino_variants.vcf.gz.tbi" "${OUTDIR}/quino_pruned.vcf.gz.tbi"
for F in quino_variants.vcf.gz quino_variants.vcf.gz.tbi quino.bed quino.bim quino.fam quino.log \
         quino.prune.in quino.prune.out quino_pruned.bed quino_pruned.bim quino_pruned.fam quino_pruned.log \
         quino_pruned.vcf.gz quino_pruned.vcf.gz.tbi; do
    mv "${WORK}/${F}" "${OUTDIR}/${F}"
done

echo
echo "SNPs (MAC >= ${MINMAC}, missing < ${MAXMISS}): ${NSNP}"
echo "after pruning:                            ${NIN}"
echo "individuals:                              ${NKEEP}"
echo "Wrote ${OUTDIR}/quino_variants.vcf.gz, quino.{bed,bim,fam}, quino.prune.{in,out},"
echo "      quino_pruned.{bed,bim,fam}, quino_pruned.vcf.gz"
echo "Finished: $(date)"
