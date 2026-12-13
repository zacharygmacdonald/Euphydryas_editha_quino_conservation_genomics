#!/usr/bin/env python3
# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# locality_environmental_values.py. Writes the inputs for the MLPE analysis of
# isolation by distance, resistance, and environment (mlpe_landscape_models.R):
# the individual 1 - IBS distance matrix with names, the environment at each
# locality, and the locality of each individual.
#
# Inputs:  $OUT_DIR/landscape/quino_ibs.mdist and quino_ibs.mdist.id
#          (genomic_distance_ibs.sh), $OUT_DIR/GEA/environment_extracted.csv
#          (gea_rda_lfmm.sh), $METADATA (sample metadata), and
#          <repo>/inputs/sample_list_quino.txt
# Outputs: $OUT_DIR/mlpe_inputs/quino_ibs_matrix.csv,
#          $OUT_DIR/mlpe_inputs/locality_environment.csv, and
#          $OUT_DIR/mlpe_inputs/individual_locality.csv
# Usage:   python3 locality_environmental_values.py
#
# The script stops if the distance matrix does not cover exactly the 59 Quino
# individuals or is not symmetric and zero on the diagonal. It warns, without
# stopping, if individuals from one locality differ in coordinates or
# environment, since collapsing the environment to one row per locality is
# lossless only when they do not.
#
# The circuitscape_node column of individual_locality.csv holds the value
# PENDING and is not used: mlpe_landscape_models.R takes the Circuitscape
# nodes from site_nodes.csv.

import csv
import os
import sys
REPO = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.environ.get("DATA_DIR", os.path.join(REPO, "data"))
OUT_DIR = os.environ.get("OUT_DIR", os.path.join(REPO, "results"))
METADATA = os.environ.get("METADATA", os.path.join(DATA_DIR, "sample_metadata.csv"))
OUT = os.path.join(OUT_DIR, "mlpe_inputs")
VARS = ["continentality", "temp_winter", "temp_summer", "precip_winter",
        "precip_summer", "EVI_median", "heatload"]


def main():
    os.makedirs(OUT, exist_ok=True)

    ### the distance matrix, with names
    ids = [l.split()[1] for l in open(f"{OUT_DIR}/landscape/quino_ibs.mdist.id")]
    M = [l.split() for l in open(f"{OUT_DIR}/landscape/quino_ibs.mdist").read().splitlines()]
    n = len(ids)
    if len(M) != n or any(len(r) != n for r in M):
        sys.exit(f"ERROR: the matrix is not {n} by {n}")
    keep = sorted(l.strip() for l in open(f"{REPO}/inputs/sample_list_quino.txt") if l.strip())
    if sorted(ids) != keep:
        sys.exit("ERROR: the matrix individuals are not the Quino keep list")
    asym = max(abs(float(M[i][j]) - float(M[j][i])) for i in range(n) for j in range(n))
    diag = max(abs(float(M[i][i])) for i in range(n))
    if asym > 1e-9 or diag > 1e-9:
        sys.exit(f"ERROR: matrix asymmetry {asym} or diagonal {diag}")
    with open(f"{OUT}/quino_ibs_matrix.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow([""] + ids)
        for name, row in zip(ids, M):
            w.writerow([name] + row)
    print(f"quino_ibs_matrix.csv: {n} by {n}, asymmetry {asym:.1e}, diagonal {diag:.1e}")

    ### the environment, one row per locality, unscaled, as the GEA extracted it
    rows = list(csv.DictReader(open(f"{OUT_DIR}/GEA/environment_extracted.csv")))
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

    ### individual to locality; the circuitscape_node column is not used
    with open(METADATA, newline="") as f:
        meta = {r["sample"].strip(): r for r in csv.DictReader(f)}
    with open(f"{OUT}/individual_locality.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["sample", "location_ID", "circuitscape_node"])
        for s in ids:
            w.writerow([s, meta[s]["location_ID"].strip(), "PENDING"])
    print(f"individual_locality.csv: {n} individuals")
    print(f"\nWrote {OUT}")


if __name__ == "__main__":
    main()
