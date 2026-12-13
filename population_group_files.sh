#!/usr/bin/env bash
# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# population_group_files.sh. Writes the population files pixy reads: five
# groupings of the Quino individuals (elevation, county, Riverside-only
# elevation, locality, and equal-size elevation replicates), from the sample
# metadata and the locality elevations, using Python.
#
# Inputs:  $METADATA (sample metadata CSV), $KEEP (default
#          <repo>/inputs/sample_list_quino.txt),
#          <repo>/inputs/locality_elevations.tsv, and $LAT_CUT
# Outputs: $OUT_DIR/pops/pop_elevation.txt, pop_county.txt,
#          pop_riverside_elev.txt, pop_locality.txt, and
#          pop_elev_equal_rep<i>.txt (i = 1 to NREP)
# Usage:   bash population_group_files.sh
#
# The files it writes are also in inputs/ (pop_*.txt), which is where the
# other scripts read them, so the analyses can run without the withheld
# metadata. Running this script regenerates them under $OUT_DIR/pops.
#
# Each file is headerless and tab separated, sample then population, which
# is the format pixy expects. Membership comes from the keep list (the 59
# Quino individuals; depth_bounds_per_individual.sh writes the same list as
# $OUT_DIR/quino_keep.txt) and from the metadata, read with Python's csv
# module because the file is quoted, has CRLF endings, and contains commas
# inside quoted fields.
#
# Five groupings:
#   elevation   localities at or above 1,100 m against the rest. Those above
#               are the high-elevation sites identified by Parmesan et al.
#               (2015) as the region of recent upslope expansion, so this is the
#               comparison used to test for colonization. The groups are
#               unequal in size.
#   county      Riverside against San Diego, split at the latitude LAT_CUT.
#   riverside_elev
#               the elevation contrast restricted to Riverside. Every
#               high-elevation individual is in Riverside, so the elevation
#               grouping above also carries the county contrast; this one
#               does not, and the two together separate elevation from
#               county.
#   locality    every locality with at least two individuals, for the
#               per-locality diversity used in the elevational regression.
#               Localities with one individual are dropped rather than
#               merged, since pi from a single genome estimates nothing.
#   elev_equal  the elevation comparison at equal sample size. Tajima's D
#               depends on the number of sequences sampled, so values from
#               groups of different size are not comparable, and the
#               difference between groups would partly measure sample size.
#               Each replicate pairs all high-elevation individuals with an
#               equal number drawn without replacement from the low-elevation
#               ones.
#               Replicates use fixed seeds, 1001 to 1000 + NREP (1001 to
#               1005 by default), so the files are reproducible, and the
#               spread across replicates shows how much the result depends
#               on which individuals were drawn.
#
# Every individual in the keep list must be present in the metadata and must
# have an elevation for its locality, or the script stops. Files are written
# to a temporary directory and moved into place only after those checks pass.
#
# Settings can be overridden from the environment: DATA_DIR, OUT_DIR,
# METADATA, KEEP, ELEV_CUT, LAT_CUT, MIN_N, and NREP.

set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DATA_DIR="${DATA_DIR:-${REPO}/data}"
OUT_DIR="${OUT_DIR:-${REPO}/results}"
METADATA="${METADATA:-${DATA_DIR}/sample_metadata.csv}"
KEEP="${KEEP:-${REPO}/inputs/sample_list_quino.txt}"
### Elevations are per locality, read only.
ELEV="${REPO}/inputs/locality_elevations.tsv"
OUTDIR="${OUT_DIR}/pops"

### ELEV_CUT: meters; separates the high-elevation localities from the rest.
### LAT_CUT: the latitude separating the two counties, withheld with the
### coordinates. MIN_N: fewest individuals for a locality to be its own
### population. NREP: equal-sample-size replicates.
ELEV_CUT="${ELEV_CUT:-1100}"
LAT_CUT="${LAT_CUT:?set LAT_CUT, the latitude separating the two counties}"
MIN_N="${MIN_N:-2}"
NREP="${NREP:-5}"

command -v python3 > /dev/null 2>&1 || { echo "ERROR: python3 not on PATH"; exit 1; }
for F in "${METADATA}" "${KEEP}" "${ELEV}"; do
    [[ -s "$F" ]] || { echo "ERROR: missing $F"; exit 1; }
done

mkdir -p "${OUTDIR}"
WORK=$(mktemp -d "${OUTDIR}/.work.XXXXXX")
trap 'rm -rf "${WORK}"' EXIT

python3 - "${METADATA}" "${KEEP}" "${ELEV}" "${WORK}" "${ELEV_CUT}" "${LAT_CUT}" "${MIN_N}" "${NREP}" <<'PY'
import csv, os, random, sys
meta, keepf, elevf, work, elev_cut, lat_cut, min_n, nrep = sys.argv[1:9]
elev_cut, lat_cut, min_n, nrep = float(elev_cut), float(lat_cut), int(min_n), int(nrep)

keep = [l.strip() for l in open(keepf) if l.strip()]
if len(set(keep)) != len(keep):
    sys.exit("ERROR: duplicate names in the keep list")

with open(meta, newline='', encoding='utf-8-sig') as f:
    rows = list(csv.DictReader(f))
for c in ('sample', 'location_ID', 'lat'):
    if c not in rows[0]:
        sys.exit(f"ERROR: column {c} not in {meta}")
info = {}
for r in rows:
    s = r['sample'].strip()
    if s in info:
        sys.exit(f"ERROR: {s} appears twice in {meta}")
    info[s] = (r['location_ID'].strip(), r['lat'].strip())

elev = {}
for n, l in enumerate(open(elevf), start=1):
    x = l.split('\t')
    if len(x) < 2:
        sys.exit(f"ERROR: line {n} of {elevf} is not locality and elevation")
    elev[x[0].strip()] = float(x[1])

missing = [s for s in keep if s not in info]
if missing:
    sys.exit(f"ERROR: {len(missing)} individuals are not in the metadata, e.g. {missing[0]}")
no_elev = sorted({info[s][0] for s in keep if info[s][0] not in elev})
if no_elev:
    sys.exit(f"ERROR: {len(no_elev)} localities have no elevation: {', '.join(no_elev)}")
bad_lat = [s for s in keep if not info[s][1]]
if bad_lat:
    sys.exit(f"ERROR: {len(bad_lat)} individuals have no latitude, e.g. {bad_lat[0]}")

def write(name, pairs):
    with open(os.path.join(work, name), 'w') as f:
        for s, p in pairs:
            f.write(f"{s}\t{p}\n")
    return pairs

# elevation
high = [s for s in keep if elev[info[s][0]] >= elev_cut]
low = [s for s in keep if elev[info[s][0]] < elev_cut]
write('pop_elevation.txt', [(s, 'high') for s in high] + [(s, 'low') for s in low])
print(f"elevation, split at {elev_cut:.0f} m: high {len(high)}, low {len(low)}")
if not high or not low:
    sys.exit("ERROR: one elevation group is empty")

# county
riv = [s for s in keep if float(info[s][1]) >= lat_cut]
sd = [s for s in keep if float(info[s][1]) < lat_cut]
write('pop_county.txt', [(s, 'Riverside') for s in riv] + [(s, 'SanDiego') for s in sd])
print(f"county, split at {lat_cut} degrees: Riverside {len(riv)}, SanDiego {len(sd)}")
if not riv or not sd:
    sys.exit("ERROR: one county group is empty")

# riverside_elev: the elevation contrast with the county contrast removed.
# Every high-elevation individual is in Riverside, so the elevation grouping
# across both counties compares Riverside individuals against a group that is
# mostly in San Diego, and any difference confounds elevation with county.
# Restricting the low group to Riverside tests elevation alone. It is defined
# from the two cuts above.
riv_set = set(riv)
rh = [s for s in high if s in riv_set]
rl = [s for s in low if s in riv_set]
if len(rh) != len(high):
    sys.exit(f"ERROR: {len(high) - len(rh)} high-elevation individuals are outside Riverside; "
             "the Riverside-only elevation contrast assumes all of them are inside it")
if len(rh) < 2 or len(rl) < 2:
    sys.exit(f"ERROR: Riverside elevation groups too small: high {len(rh)}, low {len(rl)}")
write('pop_riverside_elev.txt',
      [(s, 'RiversideHigh') for s in rh] + [(s, 'RiversideLow') for s in rl])
print(f"riverside_elev: RiversideHigh {len(rh)}, RiversideLow {len(rl)}")

# locality
by_loc = {}
for s in keep:
    by_loc.setdefault(info[s][0], []).append(s)
kept = {k: v for k, v in by_loc.items() if len(v) >= min_n}
write('pop_locality.txt', [(s, k) for k in sorted(kept) for s in kept[k]])
print(f"locality, at least {min_n} individuals: {len(kept)} of {len(by_loc)} localities, "
      f"{sum(len(v) for v in kept.values())} individuals")
if not kept:
    sys.exit("ERROR: no locality has enough individuals")

# equal sample size: all of the smaller group, an equal draw from the larger
small, large = (high, low) if len(high) <= len(low) else (low, high)
small_name, large_name = ('high', 'low') if len(high) <= len(low) else ('low', 'high')
n = len(small)
for i in range(1, nrep + 1):
    draw = random.Random(1000 + i).sample(sorted(large), n)
    write(f'pop_elev_equal_rep{i}.txt',
          [(s, small_name) for s in small] + [(s, large_name) for s in sorted(draw)])
print(f"equal sample size: {nrep} replicates of {n} against {n} "
      f"({small_name} complete, {large_name} subsampled from {len(large)})")
PY

# Every file must name only individuals from the keep list, each exactly once
for F in "${WORK}"/pop_*.txt; do
    NBAD=$( { cut -f1 "${F}" | grep -vxFf "${KEEP}" || true; } | wc -l)
    [[ "${NBAD}" -eq 0 ]] || { echo "ERROR: $(basename "${F}") names ${NBAD} individuals not in ${KEEP}"; exit 1; }
    NDUP=$(cut -f1 "${F}" | sort | uniq -d | wc -l)
    [[ "${NDUP}" -eq 0 ]] || { echo "ERROR: $(basename "${F}") names ${NDUP} individuals twice"; exit 1; }
    NPOP=$(cut -f2 "${F}" | sort -u | wc -l)
    [[ "${NPOP}" -ge 1 ]] || { echo "ERROR: $(basename "${F}") has no populations"; exit 1; }
done

mv "${WORK}"/pop_*.txt "${OUTDIR}/"

echo
echo "Wrote population files to ${OUTDIR}"
for F in "${OUTDIR}"/pop_*.txt; do
    printf "  %-28s %3d individuals, %2d populations\n" "$(basename "${F}")" \
        "$(wc -l < "${F}")" "$(cut -f2 "${F}" | sort -u | wc -l)"
done
