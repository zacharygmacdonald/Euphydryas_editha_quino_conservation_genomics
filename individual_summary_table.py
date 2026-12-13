#!/usr/bin/env python3
# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# individual_summary_table.py. One row per analyzed individual, joining the
# measurements that several later scripts need: locality, county, elevation
# group, elevation, mean sequencing depth, callable fraction, heterozygosity,
# and two measures of F_ROH.
#
# Inputs:  $METADATA (sample metadata), $KEEP (default
#          <repo>/inputs/sample_list_quino.txt), $OUT_DIR/depth/depth_bounds.tsv,
#          $OUT_DIR/callable/heterozygosity.tsv, $OUT_DIR/roh/roh_summary.tsv,
#          <repo>/inputs/pop_county.txt, <repo>/inputs/pop_elevation.txt, and
#          <repo>/inputs/locality_elevations.tsv
# Outputs: $OUT_DIR/figure_data/individual_summary.tsv
# Usage:   python3 individual_summary_table.py
#
# The values are read from the outputs that compute them, and nothing is
# recalculated here, so this table cannot disagree with its sources:
#   mean_depth          depth_bounds_per_individual.sh,
#                       $OUT_DIR/depth/depth_bounds.tsv
#   het, callable_fraction
#                       callable_sites_and_heterozygosity.sh,
#                       $OUT_DIR/callable/heterozygosity.tsv (het is
#                       heterozygous genotypes per callable base)
#   county, elevation_group
#                       the population group files, inputs/pop_county.txt and
#                       pop_elevation.txt (as written by
#                       population_group_files.sh)
#   elev_m              the locality elevation file,
#                       inputs/locality_elevations.tsv
#   F_ROH, F_ROH_all_runs
#                       runs_of_homozygosity.sh, roh_summary.tsv. F_ROH is the
#                       paper's measure and the one Figure 2d plots: the summed
#                       length of runs of at least 100 kb and quality at least
#                       MINQUAL (30) in the masked, genotype-likelihood
#                       analysis, over the length of the analyzed autosomes
#                       (the denominator of the naive rows). Shorter runs
#                       mostly reflect background linkage. F_ROH_all_runs
#                       counts runs of every length over the individual's
#                       callable span.
#
# psmc_trajectories_and_diagnostics.py, figure_data_tables.R, and the figure
# scripts read the result.

import csv
import os
import sys

REPO = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.environ.get("DATA_DIR", os.path.join(REPO, "data"))
OUT_DIR = os.environ.get("OUT_DIR", os.path.join(REPO, "results"))
METADATA = os.environ.get("METADATA", os.path.join(DATA_DIR, "sample_metadata.csv"))
KEEP = os.environ.get("KEEP", os.path.join(REPO, "inputs", "sample_list_quino.txt"))
OUT = os.path.join(OUT_DIR, "figure_data", "individual_summary.tsv")
ROH = os.path.join(OUT_DIR, "roh", "roh_summary.tsv")
DEPTH_TSV = os.path.join(OUT_DIR, "depth", "depth_bounds.tsv")
HET_TSV = os.path.join(OUT_DIR, "callable", "heterozygosity.tsv")
POP_DIR = os.path.join(REPO, "inputs")
ELEV_TSV = os.path.join(REPO, "inputs", "locality_elevations.tsv")

for f in (METADATA, KEEP, DEPTH_TSV, HET_TSV, ROH, ELEV_TSV,
          f"{POP_DIR}/pop_county.txt", f"{POP_DIR}/pop_elevation.txt"):
    if not os.path.exists(f):
        sys.exit(f"ERROR: missing {f}")


def tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


keep = [l.strip() for l in open(KEEP) if l.strip()]
with open(METADATA, newline="", encoding="utf-8-sig") as fh:
    meta = {r["sample"].strip(): r for r in csv.DictReader(fh)}
depth = {r["sample"]: r for r in tsv(DEPTH_TSV)}
het = {r["sample"]: r for r in tsv(HET_TSV)}
county = dict(l.split()[:2] for l in open(f"{POP_DIR}/pop_county.txt") if l.strip())
egroup = dict(l.split()[:2] for l in open(f"{POP_DIR}/pop_elevation.txt") if l.strip())
elev = {}
for l in open(ELEV_TSV):
    p = l.rstrip("\r\n").split("\t")
    try:
        elev[p[0].strip()] = float(p[1])
    except (IndexError, ValueError):
        pass
summ = tsv(ROH)
autosome_bp = {int(r["denominator"]) for r in summ if r["analysis"] == "naive"}
if len(autosome_bp) != 1:
    sys.exit(f"ERROR: expected one whole-autosome denominator in {ROH}, found {sorted(autosome_bp)}")
autosome_bp = autosome_bp.pop()
froh = {r["sample"]: int(r["roh_ge100kb"]) / autosome_bp for r in summ if r["analysis"] == "masked"}
froh_all = {r["sample"]: r["F_roh"] for r in summ if r["analysis"] == "masked"}

rows, missing = [], []
for s in keep:
    need = {"metadata": s in meta, "depth": s in depth, "heterozygosity": s in het,
            "county": s in county, "elevation group": s in egroup, "F_ROH": s in froh}
    if not all(need.values()):
        missing.append(f"{s} ({', '.join(k for k, v in need.items() if not v)})")
        continue
    loc = meta[s]["location_ID"].strip()
    if loc not in elev:
        missing.append(f"{s} (elevation for {loc})")
        continue
    rows.append(dict(sample=s, location_ID=loc, county=county[s],
                     elevation_group=egroup[s].capitalize(),
                     elev_m=f"{elev[loc]:.1f}",
                     mean_depth=f"{float(depth[s]['mean_depth']):.2f}",
                     callable_fraction=f"{float(het[s]['callable_fraction']):.4f}",
                     het=f"{float(het[s]['het_per_callable']):.6f}",
                     F_ROH=f"{froh[s]:.6f}",
                     F_ROH_all_runs=f"{float(froh_all[s]):.6f}"))
if missing:
    sys.exit("ERROR: incomplete inputs for " + "; ".join(missing))

os.makedirs(os.path.dirname(OUT) or ".", exist_ok=True)
cols = ["sample", "location_ID", "county", "elevation_group", "elev_m", "mean_depth",
        "callable_fraction", "het", "F_ROH", "F_ROH_all_runs"]
with open(OUT + ".tmp", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
os.replace(OUT + ".tmp", OUT)
print(f"Wrote {OUT}: {len(rows)} individuals")
