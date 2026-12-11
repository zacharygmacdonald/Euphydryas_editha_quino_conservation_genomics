#!/usr/bin/env bash
# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize and format this script.
# ============================================================
#  psmc_select_individuals.sh. Select individuals for PSMC: at each Quino locality, the
# individual with the most callable autosomal sequence.
# PSMC's resolution depends on how much sequence is callable, so callable
# span is the criterion rather than raw depth. Callable span is taken from
# the callable_sites_and_heterozygosity.sh count tables (callable genotypes per individual per autosome),
# which callable_sites_and_heterozygosity.sh has already checked against its BED spans and against genotype_and_site_filters.sh's own
# counts, so the BEDs need not be re-read here.
# Localities come from the metadata (location_ID), read with Python's csv
# module, since the file is quoted CSV with CRLF endings and commas inside
# quoted fields. Only individuals in outputs/quino_keep.txt are
# considered. Ties in callable span are broken by sample name, so the
# selection is reproducible.
# Writes outputs/psmc/psmc_samples.txt, read by array index in psmc_consensus_sequences.sh and psmc_demographic_history.sh.
# Its line count must match the --array range of psmc_demographic_history.sh; this script
# stops if it does not. Outputs are written to temporary files and moved
# into place only after all checks pass.
# Light work (30 small tables and the metadata), so it runs directly:
#   bash psmc_select_individuals.sh
# Paths can be overridden from the environment for testing (META, KEEP,
# CHROMS, COUNTS, PSMCDIR, PSMC14, EXPECT_LOC).
# ============================================================

set -euo pipefail
BASE="${BASE:-..}"   # project root; override with BASE=/path
META="${META:-${BASE}/Euphydryas_metadata_vcf_order.csv}"
KEEP="${KEEP:-${BASE}/outputs/quino_keep.txt}"
CHROMS="${CHROMS:-${BASE}/all_sites/chromosomes.txt}"
COUNTS="${COUNTS:-${BASE}/outputs/callable/counts}"
PSMCDIR="${PSMCDIR:-${BASE}/outputs/psmc}"
PSMC14="${PSMC14:-${SCRIPTS:-.}/psmc_demographic_history.sh}"
EXPECT_LOC="${EXPECT_LOC:-25}"   # Quino localities represented among the 59

command -v python3 > /dev/null 2>&1 || { echo "ERROR: python3 not on PATH"; exit 1; }
for F in "${META}" "${KEEP}" "${CHROMS}" "${PSMC14}"; do
    [[ -s "$F" ]] || { echo "ERROR: missing $F"; exit 1; }
done

mkdir -p "${PSMCDIR}"
WORK=$(mktemp -d "${PSMCDIR}/.work.XXXXXX")
trap 'rm -rf "${WORK}"' EXIT

python3 - "${META}" "${KEEP}" "${CHROMS}" "${COUNTS}" "${WORK}" <<'PY'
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
OUT="${PSMCDIR}/psmc_samples.txt"
[[ -s "${OUT}" ]] && cp "${OUT}" "${OUT}.prev"
mv "${WORK}/callable_span.tsv" "${PSMCDIR}/callable_span.tsv"
mv "${WORK}/psmc_selected.tsv" "${PSMCDIR}/psmc_selected.tsv"
mv "${WORK}/psmc_samples.txt" "${OUT}"

echo "localities: ${N}, one individual each"
awk -F'\t' '{printf "  %-6s %-24s %.1f Mb callable\n", $2, $1, $3/1e6}' "${PSMCDIR}/psmc_selected.tsv"
if [[ -s "${OUT}.prev" ]] && ! cmp -s "${OUT}" "${OUT}.prev"; then
    echo "NOTE: selection differs from the previous psmc_samples.txt (saved as .prev)"
fi
echo "Wrote ${OUT}"
