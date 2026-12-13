#!/usr/bin/env bash
# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# psmc_select_individuals.sh. Selects the individuals for PSMC: at each Quino
# locality, the individual with the most callable autosomal sequence, from the
# per-autosome callable counts and the sample metadata, using Python.
#
# Inputs:  $METADATA (sample metadata CSV), $KEEP (default
#          <repo>/inputs/sample_list_quino.txt), <repo>/inputs/chromosomes.txt,
#          $OUT_DIR/callable/counts/<chr>.callable_het.tsv (from
#          callable_sites_and_heterozygosity.sh)
# Outputs: $OUT_DIR/psmc/psmc_samples.txt (one individual per locality),
#          $OUT_DIR/psmc/psmc_selected.tsv (individual, locality, callable span),
#          $OUT_DIR/psmc/callable_span.tsv (every individual),
#          $OUT_DIR/psmc/psmc_samples.txt.prev (the previous selection, if any)
# Usage:   bash psmc_select_individuals.sh
#
# PSMC's resolution depends on how much sequence is callable, so callable
# span is the criterion, not raw depth. Callable span is taken from the count
# tables of callable_sites_and_heterozygosity.sh (callable genotypes per
# individual per autosome), which that script has already checked against its
# BED spans and against the counts from genotype_and_site_filters.sh, so the
# BEDs need not be re-read here.
#
# Localities come from the metadata (location_ID), read with Python's csv
# module, since the file is quoted CSV with CRLF endings and commas inside
# quoted fields. Only individuals in the keep list are considered.
# Ties in callable span are broken by sample name, so the selection is
# reproducible.
#
# psmc_samples.txt is read by psmc_consensus_sequences.sh and
# psmc_demographic_history.sh. Outputs are written to temporary files and
# moved into place only after all checks pass.
#
# Settings can be overridden from the environment: DATA_DIR, OUT_DIR,
# METADATA, KEEP, and EXPECT_LOC.

set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DATA_DIR="${DATA_DIR:-${REPO}/data}"
OUT_DIR="${OUT_DIR:-${REPO}/results}"
METADATA="${METADATA:-${DATA_DIR}/sample_metadata.csv}"
KEEP="${KEEP:-${REPO}/inputs/sample_list_quino.txt}"
CHROMS="${REPO}/inputs/chromosomes.txt"
COUNTS="${OUT_DIR}/callable/counts"
PSMC_OUT="${OUT_DIR}/psmc"
EXPECT_LOC="${EXPECT_LOC:-25}"   # Quino localities represented in the keep list

command -v python3 > /dev/null 2>&1 || { echo "ERROR: python3 not on PATH"; exit 1; }
for F in "${METADATA}" "${KEEP}" "${CHROMS}"; do
    [[ -s "$F" ]] || { echo "ERROR: missing $F"; exit 1; }
done

mkdir -p "${PSMC_OUT}"
WORK=$(mktemp -d "${PSMC_OUT}/.work.XXXXXX")
trap 'rm -rf "${WORK}"' EXIT

python3 - "${METADATA}" "${KEEP}" "${CHROMS}" "${COUNTS}" "${WORK}" <<'PY'
import csv, os, sys
meta, keepf, chromf, counts, work = sys.argv[1:6]
keep = [l.strip() for l in open(keepf) if l.strip()]
if len(set(keep)) != len(keep):
    sys.exit("ERROR: duplicate names in the keep list")
with open(meta, newline='', encoding='utf-8-sig') as f:
    rows = list(csv.reader(f))
hdr = [h.strip() for h in rows[0]]
col = {}
for name in ('sample', 'location_ID'):
    hits = [i for i, h in enumerate(hdr) if h == name]
    if len(hits) != 1:
        sys.exit(f"ERROR: column {name} found {len(hits)} times in {meta}")
    col[name] = hits[0]
loc = {}
for r in rows[1:]:
    if not any(x.strip() for x in r):
        continue
    s = r[col['sample']].strip()
    if s in loc:
        sys.exit(f"ERROR: {s} appears twice in {meta}")
    loc[s] = r[col['location_ID']].strip()
missing = [s for s in keep if s not in loc]
if missing:
    sys.exit(f"ERROR: {len(missing)} kept individuals not in the metadata, e.g. {missing[0]}")
autos = [l.replace('\r', '').split()[0] for l in open(chromf) if l.strip() and l.split()[0] != 'chrZ']
span = {s: 0 for s in keep}
for c in autos:
    p = os.path.join(counts, f"{c}.callable_het.tsv")
    if not os.path.isfile(p) or os.path.getsize(p) == 0:
        sys.exit(f"ERROR: missing {p}; has callable_sites_and_heterozygosity.sh finished?")
    lines = open(p).read().splitlines()
    h = lines[0].split('\t')
    if h[:2] != ['sample', 'callable']:
        sys.exit(f"ERROR: unexpected header in {p}")
    seen = set()
    for l in lines[1:]:
        x = l.split('\t')
        if x[0] not in span:
            sys.exit(f"ERROR: {x[0]} in {p} is not in the keep list")
        if x[0] in seen:
            sys.exit(f"ERROR: {x[0]} twice in {p}")
        seen.add(x[0]); span[x[0]] += int(x[1])
    if seen != set(keep):
        sys.exit(f"ERROR: {p} lacks {len(set(keep) - seen)} kept individuals")
with open(os.path.join(work, 'callable_span.tsv'), 'w') as f:
    for s in sorted(keep):
        f.write(f"{s}\t{loc[s]}\t{span[s]}\n")
best = {}
for s in sorted(keep):                     # sorted, so ties go to the first name
    l = loc[s]
    if l not in best or span[s] > span[best[l]]:
        best[l] = s
with open(os.path.join(work, 'psmc_selected.tsv'), 'w') as f:
    for l in sorted(best):
        f.write(f"{best[l]}\t{l}\t{span[best[l]]}\n")
with open(os.path.join(work, 'psmc_samples.txt'), 'w') as f:
    for l in sorted(best):
        f.write(best[l] + "\n")
print(f"autosomes: {len(autos)}; individuals: {len(keep)}; localities: {len(best)}")
PY

N=$(wc -l < "${WORK}/psmc_samples.txt")
[[ "${N}" -eq "${EXPECT_LOC}" ]] || { echo "ERROR: ${N} localities, expected ${EXPECT_LOC}"; exit 1; }

# All checks passed: keep the previous selection for comparison, then move into place
OUT="${PSMC_OUT}/psmc_samples.txt"
[[ -s "${OUT}" ]] && cp "${OUT}" "${OUT}.prev"
mv "${WORK}/callable_span.tsv" "${PSMC_OUT}/callable_span.tsv"
mv "${WORK}/psmc_selected.tsv" "${PSMC_OUT}/psmc_selected.tsv"
mv "${WORK}/psmc_samples.txt" "${OUT}"

echo "localities: ${N}, one individual each"
awk -F'\t' '{printf "  %-6s %-24s %.1f Mb callable\n", $2, $1, $3/1e6}' "${PSMC_OUT}/psmc_selected.tsv"
if [[ -s "${OUT}.prev" ]] && ! cmp -s "${OUT}" "${OUT}.prev"; then
    echo "NOTE: selection differs from the previous psmc_samples.txt (saved as .prev)"
fi
echo "Wrote ${OUT}"
