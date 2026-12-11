#!/bin/bash -l
# Software: python3 (standard library only).

# ============================================================
# Runs fst_windows_and_chromosome_divergence.py: the highest-F_ST 10 kb windows in each
# contrast, their overlap, and per-chromosome dXY against chromosome length.
#
# It reads the packaged windowed pixy tables and writes its own files; no
# existing output is touched and nothing is recomputed from the VCFs.
# ============================================================

set -euo pipefail
BASE="${BASE:-..}"   # project root; override with BASE=/path
PD="${PD:-${BASE}/outputs/v2/paper_data}"
OUTDIR="${OUTDIR:-${BASE}/outputs/v2/checks}"

echo "Started: $(date)"; echo "Host: $(hostname)"
[[ -s "fst_windows_and_chromosome_divergence.py" ]] || { echo "ERROR: missing fst_windows_and_chromosome_divergence.py"; exit 1; }
for C in county riverside_elev; do
  for S in fst dxy pi; do
    [[ -s "${PD}/pixy_${C}_10kb_${S}.csv" ]] || { echo "ERROR: missing pixy_${C}_10kb_${S}.csv"; exit 1; }
  done
done
mkdir -p "${OUTDIR}"

python3 "fst_windows_and_chromosome_divergence.py" "${PD}" "${OUTDIR}" \
  || { echo "ERROR: fst_windows_and_chromosome_divergence.py failed"; exit 1; }

for F in fst_top_windows.tsv dxy_by_chromosome.tsv dxy_length_correlation.tsv \
         fst_top_window_overlap.tsv; do
    [[ -s "${OUTDIR}/${F}" ]] || { echo "ERROR: ${F} not written"; exit 1; }
done
echo "Finished: $(date)"
