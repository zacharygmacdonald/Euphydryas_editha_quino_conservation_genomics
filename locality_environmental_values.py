#!/usr/bin/env python3
# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize and format this script.
# ============================================================
#  locality_environmental_values.py. The inputs for the MLPE analysis of isolation by distance,
# resistance, and environment, which is run separately in R.
# WHY A SCRIPT. These files leave the cluster and become the basis of a
# result, so they have to be regenerable rather than assembled by hand. The
# script also performs the checks that make them safe to use: that the
# distance matrix covers exactly the 59 Quino, that it is symmetric and zero
# on the diagonal, and that every individual from a locality shares that
# locality's coordinates and environment, which is what makes collapsing the
# environment to one row per locality lossless.
# The Circuitscape node column is deliberately left unfilled: the node map
# lives with the local analysis, not here.
# Usage: locality_environmental_values.py [OUTDIR]
# ============================================================

import csv
import os
import sys
BASE = os.environ.get("BASE", "..")
OUT = sys.argv[1] if len(sys.argv) > 1 else f"{BASE}/outputs/mlpe_inputs"
VARS = ["continentality", "temp_winter", "temp_summer", "precip_winter",
        "precip_summer", "EVI_median", "heatload"]


def main():
    os.makedirs(OUT, exist_ok=True)

    ### the distance matrix, with names
    ids = [l.split()[1] for l in open(f"{BASE}/outputs/landscape/quino_ibd.mdist.id")]
    M = [l.split() for l in open(f"{BASE}/outputs/landscape/quino_ibd.mdist").read().splitlines()]
    n = len(ids)
    if len(M) != n or any(len(r) != n for r in M):
        sys.exit(f"ERROR: the matrix is not {n} by {n}")
    keep = sorted(l.strip() for l in open(f"{BASE}/outputs/quino_keep.txt") if l.strip())
    if sorted(ids) != keep:
        sys.exit("ERROR: the matrix individuals are not the Quino keep list")
    asym = max(abs(float(M[i][j]) - float(M[j][i])) for i in range(n) for j in range(n))
    diag = max(abs(float(M[i][i])) for i in range(n))
    if asym > 1e-9 or diag > 1e-9:
        sys.exit(f"ERROR: matrix asymmetry {asym} or diagonal {diag}")
    with open(f"{OUT}/quino_ibd_matrix.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow([""] + ids)
        for name, row in zip(ids, M):
            w.writerow([name] + row)
    print(f"quino_ibd_matrix.csv: {n} by {n}, asymmetry {asym:.1e}, diagonal {diag:.1e}")

    ### the environment, one row per locality, unscaled, as the GEA extracted it
    rows = list(csv.DictReader(open(f"{BASE}/outputs/GEA/environment_extracted.csv")))
    byloc = {}
    for r in rows:
        byloc.setdefault(r["location_ID"], []).append(r)
    bad = 0
    for loc, rs in byloc.items():
        if len({(r["lat"], r["lon"]) for r in rs}) > 1 or len({tuple(r[v] for v in VARS) for r in rs}) > 1:
            bad += 1
            print(f"  WARNING: {loc} has individuals with different coordinates or environment")
    with open(f"{OUT}/locality_environment.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["location_ID", "lat", "lon", "n_individuals"] + VARS)
        for loc in sorted(byloc):
            r = byloc[loc][0]
            w.writerow([loc, r["lat"], r["lon"], len(byloc[loc])] + [r[v] for v in VARS])
    print(f"locality_environment.csv: {len(byloc)} localities, "
          f"localities with inconsistent values: {bad}")

    ### individual to locality, with the node column left for the local analysis
    with open(f"{BASE}/Euphydryas_metadata_vcf_order.csv", newline="") as f:
        meta = {r["sample"].strip(): r for r in csv.DictReader(f)}
    with open(f"{OUT}/individual_locality.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["sample", "location_ID", "circuitscape_node"])
        for s in ids:
            w.writerow([s, meta[s]["location_ID"].strip(), "PENDING"])
    print(f"individual_locality.csv: {n} individuals, node column left as PENDING")
    print(f"\nWrote {OUT}")


if __name__ == "__main__":
    main()
