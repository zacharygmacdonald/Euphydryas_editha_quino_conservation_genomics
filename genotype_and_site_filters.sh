#!/usr/bin/env bash
# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize and format this script.

# ============================================================
#  genotype_and_site_filters.sh. Masked Quino all-sites call set, one file per autosome.
# This is the single input for every all-sites analysis in
# (heterozygosity, pixy, SFS, SMC++, PSMC, ROH) and for the variant set in
# 04. The old analyses each read the raw 311-sample file and filtered it
# differently or not at all. Site-level fields in that file (ALT lists, QUAL,
# INFO, FILTER) describe all of E. editha, so sites multiallelic elsewhere
# broke the Quino analyses. Every filter is therefore applied once, here, to
# the 59 Quino individuals only.
# One array task per autosome, in the order of all_sites/chromosomes.txt with
# chrZ skipped (chrZ is not genotyped).
# STEPS, in order
#  1. Subset to the 59 (outputs/quino_keep.txt, from depth_bounds_per_individual.sh) and trim ALT
#     alleles no Quino individual carries (bcftools view -S -a). A record
#     whose ALT becomes "." is invariant in Quino.
#  2. Strip INFO and FILTER, which were computed from all 311 samples, and
#     every FORMAT field except GT, AD, DP, GQ, RGQ, and PL. AC and AN are
#     recomputed from the Quino genotypes at the end.
#  3. Positions with two or more records are dropped entirely. They are rare
#     (none in chr1:1-2 Mb) and there is no principled way to choose between
#     conflicting calls.
#  4. Genotypes are masked (set to./.), individual by individual, in this
#     order of precedence:
#       a. carries a non-SNP allele: a spanning deletion (*), an indel, or an
#          MNP. Masking the genotype rather than dropping the record keeps
#          the site for everyone else; 28% of records carry * somewhere in
#          E. editha. A "padded SNP" (REF CG, ALT TG: same length, differing
#          only at the first base) is a SNP written against a longer REF
#          because of a deletion elsewhere; bcftools classifies it as a SNP,
#          and it is kept and rewritten as C>T in an earlier step.
#       b. DP outside that individual's inclusive bounds from depth_bounds_per_individual.sh
#          (min_dp <= DP <= max_dp), or DP missing.
#       c. GQ < 20, or missing. RGQ is used where the record has no GQ, as
#          at GATK invariant records.
#     Genotypes with any missing allele are written as./. and counted as
#     already missing.
#  5. QUAL >= 30 is required of records that are variant AFTER an earlier step: at
#     least one unmasked Quino genotype carries a SNP allele. A failing
#     record is dropped for everyone; a variant record with QUAL "." fails.
#     QUAL is not applied to any other record: GATK's QUAL describes the
#     alleles of all 311 samples, so at a record whose only Quino ALTs were
#     * or indel alleles, or whose SNP carriers were all masked, it measures
#     confidence in alleles that play no part in the Quino genotypes kept.
#  6. Excess heterozygosity: a record is dropped when at least 90% of its
#     unmasked Quino genotypes are heterozygous, among records with at least
#     10 unmasked genotypes. Near-fixed heterozygosity is the signature of
#     collapsed paralogs, which the depth ceiling does not always catch.
#     The test is on integers (10 x het >= 9 x called).
#  7. ALT alleles no longer carried after masking are trimmed (bcftools
#     view -a, a separate command from an earlier step). A record can become
#     invariant here; it is kept, since its remaining genotypes are valid
#     calls.
#  8. REF and ALT are cut to their first base. After an earlier step every remaining
#     allele is a SNP or padded SNP, so this reduces a padded SNP (CG>TG) to
#     the single differing base (C>T); any other allele stops the script.
#     One record per position, and no record now spans a following
#     position.
#  9. Records whose REF base is not A, C, G, or T are dropped before an earlier step
#     (a SNP cannot be classified against an ambiguous base). None were
#     found in chr1:1-2 Mb.
# Per-individual genotype counts are tallied only for records that are
# written, so they equal the genotypes in the output (callable_sites_and_heterozygosity.sh checks this).
# QUAL, GQ, AD, DP, RGQ, and PL are kept as GATK wrote them. PL and AD are
# subset to the remaining alleles by bcftools in steps 1 and 7.
# FAILURE. bcftools 1.22 can print a read error and still exit 0 (found in
# depth_bounds_per_individual.sh), so every stage's stderr is captured and any message stops the task.
# Output is written to a temporary directory and moved into place only after
# the record counts from each stage agree and the index is built, so a failed
# task leaves any earlier output for that chromosome untouched.
# BOUNDS, OUTDIR, CHRNAME) and REGION restricts the task to one region
# (records starting inside it only), so the same script can be pointed at a
# subset. The defaults are the production values.
# OUTPUTS, per autosome
#   outputs/masked/<chr>.quino_masked.vcf.gz (+.tbi)
#   outputs/masked/stats/<chr>.sites.tsv       site counts at each step
#   outputs/masked/stats/<chr>.genotypes.tsv   per-individual genotype counts
# ============================================================


set -euo pipefail
BASE="${BASE:-..}"   # project root; override with BASE=/path
ALLSITES="${ALLSITES:-${BASE}/all_sites}"
CHROMS="${CHROMS:-${ALLSITES}/chromosomes.txt}"
KEEP="${KEEP:-${BASE}/outputs/quino_keep.txt}"
BOUNDS="${BOUNDS:-${BASE}/outputs/depth/depth_bounds.tsv}"
OUTDIR="${OUTDIR:-${BASE}/outputs/masked}"
REGION="${REGION:-}"

EXPECT="${EXPECT:-59}"   # Quino individuals
MINQUAL=30               # site QUAL, variant-in-Quino records only
MINGQ=20                 # genotype GQ, or RGQ where there is no GQ
HET_MINCALLED=10         # excess-heterozygosity test needs this many called genotypes
HET_FRAC_NUM=9           # and drops the record at het / called >= 9/10
HET_FRAC_DEN=10

echo "Started: $(date)"
echo "Host:    $(hostname)"

command -v bcftools > /dev/null 2>&1 || { echo "ERROR: bcftools not on PATH"; exit 1; }
for F in "${CHROMS}" "${KEEP}" "${BOUNDS}"; do
    [[ -s "$F" ]] || { echo "ERROR: missing $F"; exit 1; }
done

# ------------------------------------------------------------
# Which autosome
# ------------------------------------------------------------

if [[ -z "${CHRNAME:-}" ]]; then
    TASK="${SLURM_ARRAY_TASK_ID:?ERROR: no SLURM_ARRAY_TASK_ID and no CHRNAME}"
    CHRNAME=$(awk '{sub(/\r$/, "")} NF && $1 != "chrZ" {n++; if (n == t) {print $1; exit}}' t="${TASK}" "${CHROMS}")
    [[ -n "${CHRNAME}" ]] || { echo "ERROR: no autosome number ${TASK} in ${CHROMS}"; exit 1; }
fi
[[ "${CHRNAME}" != "chrZ" ]] || { echo "ERROR: chrZ is not genotyped"; exit 1; }
IN="${ALLSITES}/${CHRNAME}.all_sites.vcf.gz"
[[ -s "${IN}" && -s "${IN}.tbi" ]] || { echo "ERROR: missing ${IN} or its index"; exit 1; }
echo "Autosome: ${CHRNAME}${REGION:+ region ${REGION}}"

# ------------------------------------------------------------
# Inputs from depth_bounds_per_individual.sh
# ------------------------------------------------------------

mkdir -p "${OUTDIR}/stats"
WORK=$(mktemp -d "${OUTDIR}/.work.${CHRNAME}.XXXXXX")
trap 'rm -rf "${WORK}"' EXIT

NKEEP=$(wc -l < "${KEEP}")
[[ "${NKEEP}" -eq "${EXPECT}" ]] || { echo "ERROR: ${KEEP} has ${NKEEP} names, expected ${EXPECT}"; exit 1; }
bcftools query -l "${IN}" > "${WORK}/insample.txt"
NABS=$( { grep -vxFf "${WORK}/insample.txt" "${KEEP}" || true; } | wc -l)
[[ "${NABS}" -eq 0 ]] || { echo "ERROR: ${NABS} kept individuals absent from ${IN}"; exit 1; }

# Every kept individual needs exactly one row of numeric bounds, floor below ceiling
awk -F'\t' 'NR==FNR {k[$1]; next}
    FNR==1 {for (i = 1; i <= NF; i++) c[$i] = i
            if (!("sample" in c) || !("min_dp" in c) || !("max_dp" in c)) {print "ERROR: bounds header lacks sample, min_dp, or max_dp"; bad = 1; exit}
            next}
    {s = $c["sample"]; lo = $c["min_dp"]; hi = $c["max_dp"]
     if (s in seen) {print "ERROR: " s " twice in bounds"; bad = 1}
     seen[s]
     if (lo !~ /^[0-9]+$/ || hi !~ /^[0-9]+$/ || lo + 0 < 1 || lo + 0 >= hi + 0) {print "ERROR: bad bounds for " s ": " lo " " hi; bad = 1}}
    END {if (bad) exit 1
         for (s in k) if (!(s in seen)) {print "ERROR: " s " has no depth bounds"; bad = 1}
         exit bad}' "${KEEP}" "${BOUNDS}"

OUT="${OUTDIR}/${CHRNAME}.quino_masked.vcf.gz"
SITES="${OUTDIR}/stats/${CHRNAME}.sites.tsv"
GENOS="${OUTDIR}/stats/${CHRNAME}.genotypes.tsv"

REGARGS=()
[[ -n "${REGION}" ]] && REGARGS=(-r "${REGION}" --regions-overlap pos)

# ------------------------------------------------------------
# Steps 1 to 8. Each stage's stderr goes to its own file. Strict mode is
# suspended around the pipeline so every stage's messages can be reported
# before the task stops.
# ------------------------------------------------------------

echo "processing $(date +%T)"

set +e
bcftools view --threads 2 "${REGARGS[@]}" -S "${KEEP}" -a -Ou "${IN}" 2> "${WORK}/e1.view" \
| bcftools annotate -x 'INFO,FILTER,^FORMAT/GT,FORMAT/AD,FORMAT/DP,FORMAT/GQ,FORMAT/RGQ,FORMAT/PL' -Ov 2> "${WORK}/e2.annotate" \
| awk -F'\t' -v OFS='\t' -v bounds="${BOUNDS}" -v minq="${MINQUAL}" -v mingq="${MINGQ}" \
      -v hmin="${HET_MINCALLED}" -v hnum="${HET_FRAC_NUM}" -v hden="${HET_FRAC_DEN}" \
      -v nkeep="${NKEEP}" -v sitesf="${WORK}/sites1.tsv" -v genof="${WORK}/genotypes.tsv" '
    # An allele is usable if it is a SNP against REF, allowing the shared
    # padding GATK adds when a deletion elsewhere lengthens REF.
    function snp_ok(ref, alt) {
        return (alt ~ /^[ACGT]+$/ && length(alt) == length(ref) &&
                substr(alt, 2) == substr(ref, 2) && substr(alt, 1, 1) != substr(ref, 1, 1))
    }
    function die(msg) { print "ERROR: " msg > "/dev/stderr"; failed = 1; exit 1 }
    function process(line,   f, n, na, alt, ok, i, k, nk, igt, idp, iq, j, v, m, gt, a, na2, r, dp, q, s, rs, called, het, variant, lowq) {
        n = split(line, f, "\t")
        if (n != ns) die("record at " f[2] " has " n " columns, header has " ns)
        rec_single++
        if (toupper(substr(f[4], 1, 1)) !~ /^[ACGT]$/) { ref_drop++; return }
        ok[0] = 1
        na = (f[5] == "." ? 0 : split(f[5], alt, ","))
        for (i = 1; i <= na; i++) ok[i] = snp_ok(f[4], alt[i])
        nk = split(f[9], k, ":"); igt = idp = iq = 0
        for (i = 1; i <= nk; i++) {
            if (k[i] == "GT") igt = i
            else if (k[i] == "DP") idp = i
            else if (k[i] == "GQ") iq = i
        }
        if (!iq) for (i = 1; i <= nk; i++) if (k[i] == "RGQ") iq = i
        if (igt != 1) die("GT is not the first FORMAT field at " f[2])
        for (j = 10; j <= n; j++) {
            m = split(f[j], v, ":"); gt = v[1]
            if (gt ~ /\./) { r = "missing" }
            else {
                na2 = split(gt, a, /[\/|]/)
                if (na2 != 2 || a[1] !~ /^[0-9]+$/ || a[2] !~ /^[0-9]+$/ || a[1] + 0 > na || a[2] + 0 > na)
                    die("unexpected genotype " gt " at " f[2])
                if (!ok[a[1] + 0] || !ok[a[2] + 0]) r = "nonsnp"
                else {
                    dp = (idp && idp <= m) ? v[idp] : "."
                    if (dp !~ /^[0-9]+$/ || dp + 0 < lo[j] || dp + 0 > hi[j]) r = "depth"
                    else {
                        q = (iq && iq <= m) ? v[iq] : "."
                        if (q !~ /^[0-9]+$/ || q + 0 < mingq) r = "gq"
                        else r = "kept"
                    }
                }
            }
            rs[j] = r
            if (r == "kept") {
                called++
                if (a[1] + 0 != a[2] + 0) het++
                if (a[1] + 0 > 0 || a[2] + 0 > 0) variant = 1
            } else {
                v[1] = "./."
                f[j] = v[1]; for (i = 2; i <= m; i++) f[j] = f[j] ":" v[i]
            }
        }
        # Site filters on the masked genotypes
        lowq = (f[6] == "." || f[6] + 0 < minq)
        if (variant && lowq) { qual_drop++; return }
        if (called >= hmin && hden * het >= hnum * called) { het_drop++; return }
        if (variant) var_kept++
        else { inv_kept++; if (f[5] != "." && lowq) lowq_kept_inv++ }
        for (j = 10; j <= n; j++) cnt[j, rs[j]]++
        out1++
        s = f[1]; for (i = 2; i <= n; i++) s = s OFS f[i]
        print s
    }
    function flush() {
        if (nbuf == 1) process(buf)
        else if (nbuf > 1) { dup_pos++; dup_rec += nbuf }
        nbuf = 0
    }
    BEGIN {
        while ((getline l < bounds) > 0) {
            nb++; split(l, b, "\t")
            if (nb == 1) { for (i in b) bc[b[i]] = i; continue }
            blo[b[bc["sample"]]] = b[bc["min_dp"]] + 0; bhi[b[bc["sample"]]] = b[bc["max_dp"]] + 0
        }
        close(bounds)
    }
    /^##/ { print; next }
    /^#CHROM/ {
        for (j = 10; j <= NF; j++) {
            if (!($j in blo)) die("no depth bounds for " $j)
            lo[j] = blo[$j]; hi[j] = bhi[$j]; name[j] = $j
        }
        ns = NF
        print "##quino_genotype_filters=<Description=\"Quino subset (" nkeep "), ALTs trimmed; duplicate positions dropped; genotypes masked for non-SNP alleles, DP outside per-individual depth_bounds_per_individual.sh bounds, GQ (or RGQ)<" mingq "; QUAL>=" minq " on records variant after masking; records dropped where het/called>=" hnum "/" hden " with called>=" hmin "; ALTs re-trimmed; REF/ALT cut to first base; INFO recomputed (AC, AN)\">"
        print; next
    }
    {
        if (!ns) die("record before #CHROM header")
        if ($2 + 0 < lastpos) die("records out of order at " $2)
        lastpos = $2 + 0
        if (nbuf && $2 == bufpos) { nbuf++; next }
        flush()
        buf = $0; bufpos = $2; nbuf = 1
    }
    END {
        if (failed) exit 1
        flush()
        rec_in = rec_single + dup_rec
        printf "step\tcount\n" > sitesf
        printf "records_in\t%d\n", rec_in > sitesf
        printf "duplicate_positions_dropped\t%d\n", dup_pos > sitesf
        printf "duplicate_records_dropped\t%d\n", dup_rec > sitesf
        printf "ref_not_ACGT_dropped\t%d\n", ref_drop > sitesf
        printf "variant_after_masking_qual_fail_dropped\t%d\n", qual_drop > sitesf
        printf "excess_het_dropped\t%d\n", het_drop > sitesf
        printf "variant_after_masking_kept\t%d\n", var_kept > sitesf
        printf "invariant_after_masking_kept\t%d\n", inv_kept > sitesf
        printf "low_qual_alt_kept_as_invariant\t%d\n", lowq_kept_inv > sitesf
        printf "records_after_masking\t%d\n", out1 > sitesf
        printf "sample\tkept\tmasked_nonsnp\tmasked_depth\tmasked_gq\tmissing_in_input\n" > genof
        for (j = 10; j <= ns; j++)
            printf "%s\t%d\t%d\t%d\t%d\t%d\n", name[j], cnt[j, "kept"], cnt[j, "nonsnp"], cnt[j, "depth"], cnt[j, "gq"], cnt[j, "missing"] > genof
    }' 2> "${WORK}/e3.mask" \
| bcftools view -a -Ov - 2> "${WORK}/e4.trim" \
| awk -F'\t' -v OFS='\t' -v sitesf="${WORK}/sites2.tsv" '
    function die(msg) { print "ERROR: " msg > "/dev/stderr"; failed = 1; exit 1 }
    /^#/ { print; next }
    {
        if ($2 + 0 <= lastpos) die("duplicate or unsorted position " $2 " after masking")
        lastpos = $2 + 0
        if (length($4) > 1 || $5 != ".") {
            na = ($5 == "." ? 0 : split($5, alt, ","))
            s = ""
            for (i = 1; i <= na; i++) {
                if (length(alt[i]) != length($4) || substr(alt[i], 2) != substr($4, 2) || alt[i] !~ /^[ACGT]+$/)
                    die("non-SNP allele " alt[i] " remains at " $2)
                s = s (i > 1 ? "," : "") substr(alt[i], 1, 1)
            }
            if (na) $5 = s
            if (length($4) > 1) { padded++; $4 = substr($4, 1, 1) }
        }
        if ($5 == ".") inv++; else var++
        print
    }
    END {
        if (failed) exit 1
        printf "records_out\t%d\nvariant_out\t%d\ninvariant_out\t%d\nref_cut_to_first_base\t%d\n", var + inv, var, inv, padded > sitesf
    }' 2> "${WORK}/e5.cut" \
| bcftools +fill-tags - -Ou -- -t AN,AC 2> "${WORK}/e6.tags" \
| bcftools view --threads 2 -Oz -o "${WORK}/out.vcf.gz" - 2> "${WORK}/e7.write"
PS=("${PIPESTATUS[@]}")
set -e

FAIL=0
for E in "${WORK}"/e*.*; do
    if [[ -s "${E}" ]]; then
        echo "ERROR: stage ${E##*/} reported:"; cat "${E}"; FAIL=1
    fi
done
for i in "${!PS[@]}"; do
    [[ "${PS[$i]}" -eq 0 ]] || { echo "ERROR: pipeline stage $((i + 1)) exited ${PS[$i]}"; FAIL=1; }
done
[[ "${FAIL}" -eq 0 ]] || exit 1
echo "processed $(date +%T)"

bcftools index -t "${WORK}/out.vcf.gz"

# ------------------------------------------------------------
# Checks: the counts from each stage must agree with each other and with
# the indexed output.
# ------------------------------------------------------------

get () { awk -v k="$2" '$1 == k {print $2}' "$1"; }
IN_N=$(get "${WORK}/sites1.tsv" records_in)
AFTER1=$(get "${WORK}/sites1.tsv" records_after_masking)
OUT_N=$(get "${WORK}/sites2.tsv" records_out)
IDX_N=$(bcftools index -n "${WORK}/out.vcf.gz")
DROPPED=$(awk '$1 ~ /dropped$/ && $1 != "duplicate_positions_dropped" {s += $2} END {print s + 0}' "${WORK}/sites1.tsv")
echo "records in ${IN_N}, dropped ${DROPPED}, after masking ${AFTER1}, written ${OUT_N}, indexed ${IDX_N}"
[[ $((IN_N - DROPPED)) -eq "${AFTER1}" ]] || { echo "ERROR: site counts do not add up"; exit 1; }
[[ "${AFTER1}" -eq "${OUT_N}" ]] || { echo "ERROR: bcftools view -a changed the record count"; exit 1; }
[[ "${OUT_N}" -eq "${IDX_N}" ]]  || { echo "ERROR: index count differs from records written"; exit 1; }
[[ "${OUT_N}" -gt 0 ]]           || { echo "ERROR: no records written"; exit 1; }
# A record variant after masking keeps a carried SNP allele through the
# re-trim, and no other record can, so the two variant counts must agree.
[[ "$(get "${WORK}/sites1.tsv" variant_after_masking_kept)" -eq "$(get "${WORK}/sites2.tsv" variant_out)" ]] || {
    echo "ERROR: variant count after masking differs from variant records written"; exit 1; }
NS_OUT=$(bcftools query -l "${WORK}/out.vcf.gz" | wc -l)
[[ "${NS_OUT}" -eq "${NKEEP}" ]] || { echo "ERROR: ${NS_OUT} samples in output"; exit 1; }

cat "${WORK}/sites1.tsv" "${WORK}/sites2.tsv" > "${WORK}/sites.tsv"

# All checks passed: move into place. The old index is removed first, so a
# reader never pairs the new VCF with a stale index.
rm -f "${OUT}.tbi"
mv "${WORK}/out.vcf.gz" "${OUT}"
mv "${WORK}/out.vcf.gz.tbi" "${OUT}.tbi"
mv "${WORK}/sites.tsv" "${SITES}"
mv "${WORK}/genotypes.tsv" "${GENOS}"

echo
column -t "${SITES}"
echo
echo "Wrote ${OUT}"
echo "Wrote ${SITES}"
echo "Wrote ${GENOS}"
echo "Finished: $(date)"
