#!/usr/bin/env bash
# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# joint_genotyping.sh. Joint genotyping of all sites, variant and invariant, for all 311 individuals together, one chromosome at a time, with GATK GenomicsDBImport and GenotypeGVCFs.
#
# Inputs:  $REFERENCE (reference assembly, with ${REFERENCE}.fai and the .dict beside it), $SAMPLE_MAP (sample name, tab, gVCF path), <repo>/inputs/chromosomes.txt (chromosome name, tab, accession)
# Outputs: $OUT_DIR/all_sites/<chr>.all_sites.vcf.gz (+.tbi), one per chromosome; GenomicsDB workspaces under $OUT_DIR/all_sites/tmp/<chr>/
# Usage:   bash joint_genotyping.sh [chromosome]   (with no argument, every chromosome in inputs/chromosomes.txt in turn)

# Every line of inputs/chromosomes.txt is genotyped, chrZ included.
#
# Buffer size. With 311 samples, some gVCF records exceed GATK's default
# GenomicsDB read buffer (16 KiB) and abort the import with
# File2TileDBBinaryException, so it is raised to 16 MiB (16777216 bytes). The
# buffer is allocated per reader thread, so much larger values risk running
# out of memory.
#
# Resumability. The temporary folder is keyed to the chromosome and is not
# deleted on exit, so a failed or interrupted run can reuse a completed
# GenomicsDB workspace instead of re-importing 311 gVCFs. Remove
# $OUT_DIR/all_sites/tmp once every chromosome has finished.


set -e
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DATA_DIR="${DATA_DIR:-${REPO}/data}"
OUT_DIR="${OUT_DIR:-${REPO}/results}"
REFERENCE="${REFERENCE:-${DATA_DIR}/reference/ilEupEdit1.0.hap1.fna}"
SAMPLE_MAP="${SAMPLE_MAP:-${DATA_DIR}/gvcf/sample_map.txt}"
CHROMS="${REPO}/inputs/chromosomes.txt"
ALLSITES_DIR="${OUT_DIR}/all_sites"
TMPROOT="${ALLSITES_DIR}/tmp"

### heterozygosity estimated from the reference assembly, passed to GenotypeGVCFs as the prior
HET=0.0221

# With no argument, genotype every chromosome in the list in turn, stopping
# at the first failure.
if [[ $# -eq 0 ]]; then
    [[ -s "$CHROMS" ]] || { echo "ERROR: missing or empty: $CHROMS"; exit 1; }
    for C in $(awk -F'\t' '{sub(/\r$/, "")} NF {print $1}' "$CHROMS"); do
        bash "${BASH_SOURCE[0]}" "$C" || { echo "ERROR: ${C} failed"; exit 1; }
    done
    exit 0
fi
CHRNAME="$1"

echo "Started: $(date)"

command -v gatk > /dev/null 2>&1 || {
    echo "ERROR: gatk not on PATH"
    exit 1
}

for F in "$REFERENCE" "${REFERENCE}.fai" "${REFERENCE%.*}.dict" "$CHROMS" "$SAMPLE_MAP"; do
    [[ -s "$F" ]] || { echo "ERROR: missing or empty: $F"; exit 1; }
done

CHRACC=$(awk -F'\t' -v c="$CHRNAME" '{sub(/\r$/, "")} $1 == c {print $2; exit}' "$CHROMS")

[[ -n "$CHRACC" ]] || { echo "ERROR: no chromosome ${CHRNAME} in ${CHROMS}"; exit 1; }

echo "Chromosome: ${CHRNAME} (${CHRACC})"

mkdir -p "$ALLSITES_DIR"
OUTPUT=${ALLSITES_DIR}/${CHRNAME}.all_sites.vcf.gz

if [[ -s "$OUTPUT" && -s "${OUTPUT}.tbi" ]]; then
    echo "Already complete. Skipping ${CHRNAME}."
    exit 0
fi

rm -f "$OUTPUT" "${OUTPUT}.tbi"

mkdir -p "$TMPROOT"
CHR_TMP=${TMPROOT}/${CHRNAME}
mkdir -p "$CHR_TMP"
[[ -d "$CHR_TMP" && -w "$CHR_TMP" ]] || { echo "ERROR: temporary folder not usable: $CHR_TMP"; exit 1; }

echo "Temporary folder: ${CHR_TMP}"
df -h "$TMPROOT" | tail -1

DB=${CHR_TMP}/gendb_${CHRNAME}

# GenomicsDBImport refuses to write into an existing workspace, so a
# partial import must be removed before retrying. A complete import
# is marked by __tiledb_workspace.tdb and is reused as-is.
SKIP_IMPORT=no
if [[ -d "$DB" ]]; then
    if [[ -f "${DB}/__tiledb_workspace.tdb" && -f "${DB}/vidmap.json" && -f "${DB}/callset.json" ]]; then
        echo "Complete GenomicsDB workspace already present. Skipping import."
        SKIP_IMPORT=yes
    else
        echo "Workspace present but incomplete. Removing and re-importing."
        rm -rf "$DB"
    fi
fi

if [[ "$SKIP_IMPORT" == "no" ]]; then

    echo "GenomicsDBImport: ${CHRNAME}"

    gatk --java-options "-Xmx120G -Xms16G -Djava.io.tmpdir=${CHR_TMP}" GenomicsDBImport \
        --genomicsdb-workspace-path "$DB" \
        --sample-name-map "$SAMPLE_MAP" \
        -L "$CHRACC" \
        --batch-size 50 \
        --reader-threads 4 \
        --genomicsdb-vcf-buffer-size 16777216 \
        --genomicsdb-shared-posixfs-optimizations true \
        --tmp-dir "$CHR_TMP"

fi

[[ -d "$DB" ]] || { echo "ERROR: GenomicsDB workspace not created"; exit 1; }

echo "Workspace size:"
du -sh "$DB"

echo "GenotypeGVCFs: ${CHRNAME}"

gatk --java-options "-Xmx64G -Xms16G -Djava.io.tmpdir=${CHR_TMP}" GenotypeGVCFs \
    -R "$REFERENCE" \
    -V "gendb://${DB}" \
    -L "$CHRACC" \
    --include-non-variant-sites \
    --sample-ploidy 2 \
    --standard-min-confidence-threshold-for-calling 0 \
    --heterozygosity "$HET" \
    --tmp-dir "$CHR_TMP" \
    -O "$OUTPUT"

[[ -s "$OUTPUT" ]] || { echo "ERROR: no output VCF"; exit 1; }
[[ -s "${OUTPUT}.tbi" ]] || { echo "ERROR: no output index"; exit 1; }

echo "Output size:"
ls -lh "$OUTPUT"

echo "DONE: ${CHRNAME}"
echo "Finished: $(date)"
