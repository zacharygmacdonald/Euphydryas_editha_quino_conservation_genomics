#!/usr/bin/env bash
# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.

# ============================================================
# Joint all-sites genotyping, parallelised by chromosome.
# One array task per chromosome, all 311 individuals together.
#
# Buffer size. With 311 samples, some gVCF records exceed GATK's default
# GenomicsDB read buffer (16 KiB) and abort the import with
# File2TileDBBinaryException, so it is raised to 16 MiB (16777216 bytes). The
# buffer is allocated per reader thread, so much larger values risk running
# out of memory.
#
# Resumability. Scratch is keyed to the chromosome and is not deleted on exit,
# so a failed or timed-out task can reuse a completed GenomicsDB workspace
# instead of re-importing 311 gVCFs. Clean up ${SCRATCH} manually once the
# array finishes.
# ============================================================


set -e
BASE="${BASE:-..}"   # project root; override with BASE=/path
REF=${BASE}/reference/ilEupEdit1.0.hap1.fna
OUTDIR=${BASE}/all_sites
CHROMS=${OUTDIR}/chromosomes.txt
SAMPLEMAP=${OUTDIR}/sample_map.txt
SCRATCH=${BASE}/tmp

### heterozygosity estimated from the reference assembly, passed to GenotypeGVCFs as the prior
HET=0.0221

echo "Started: $(date)"
echo "Host:    $(hostname)"
echo "Task:    ${SLURM_ARRAY_TASK_ID}"

command -v gatk > /dev/null 2>&1 || {
    echo "ERROR: gatk not on PATH"
    echo "PATH=${PATH}"
    exit 1
}

[[ -n "$BASE" && -d "$BASE" ]] || { echo "ERROR: BASE unset or missing: '$BASE'"; exit 1; }
[[ -n "$SCRATCH" ]]           || { echo "ERROR: SCRATCH unset"; exit 1; }

for F in "$REF" "${REF}.fai" "${BASE}/reference/ilEupEdit1.0.hap1.dict" "$CHROMS" "$SAMPLEMAP"; do
    [[ -s "$F" ]] || { echo "ERROR: missing or empty: $F"; exit 1; }
done

LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$CHROMS")
CHRNAME=$(echo "$LINE" | cut -f1)
CHRACC=$(echo "$LINE"  | cut -f2)

[[ -n "$CHRACC" ]] || { echo "ERROR: no chromosome for task ${SLURM_ARRAY_TASK_ID}"; exit 1; }

echo "Chromosome: ${CHRNAME} (${CHRACC})"

OUTPUT=${OUTDIR}/${CHRNAME}.all_sites.vcf.gz

if [[ -s "$OUTPUT" && -s "${OUTPUT}.tbi" ]]; then
    echo "Already complete. Skipping ${CHRNAME}."
    exit 0
fi

rm -f "$OUTPUT" "${OUTPUT}.tbi"

mkdir -p "$SCRATCH"
TMPBASE=${SCRATCH}/${CHRNAME}
mkdir -p "$TMPBASE"
[[ -d "$TMPBASE" && -w "$TMPBASE" ]] || { echo "ERROR: scratch not usable: $TMPBASE"; exit 1; }

echo "Scratch: ${TMPBASE}"
df -h "$SCRATCH" | tail -1

DB=${TMPBASE}/gendb_${CHRNAME}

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

    gatk --java-options "-Xmx120G -Xms16G -Djava.io.tmpdir=${TMPBASE}" GenomicsDBImport \
        --genomicsdb-workspace-path "$DB" \
        --sample-name-map "$SAMPLEMAP" \
        -L "$CHRACC" \
        --batch-size 50 \
        --reader-threads 4 \
        --genomicsdb-vcf-buffer-size 16777216 \
        --genomicsdb-shared-posixfs-optimizations true \
        --tmp-dir "$TMPBASE"

fi

[[ -d "$DB" ]] || { echo "ERROR: GenomicsDB workspace not created"; exit 1; }

echo "Workspace size:"
du -sh "$DB"

echo "GenotypeGVCFs: ${CHRNAME}"

gatk --java-options "-Xmx64G -Xms16G -Djava.io.tmpdir=${TMPBASE}" GenotypeGVCFs \
    -R "$REF" \
    -V "gendb://${DB}" \
    -L "$CHRACC" \
    --include-non-variant-sites \
    --sample-ploidy 2 \
    --standard-min-confidence-threshold-for-calling 0 \
    --heterozygosity "$HET" \
    --tmp-dir "$TMPBASE" \
    -O "$OUTPUT"

[[ -s "$OUTPUT" ]] || { echo "ERROR: no output VCF"; exit 1; }
[[ -s "${OUTPUT}.tbi" ]] || { echo "ERROR: no output index"; exit 1; }

echo "Output size:"
ls -lh "$OUTPUT"

echo "DONE: ${CHRNAME}"
echo "Finished: $(date)"
