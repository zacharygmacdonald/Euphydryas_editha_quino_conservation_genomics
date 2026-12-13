#!/usr/bin/env python3
# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# per_individual_table.py. One row per analysed individual, joining the
# measurements that several later scripts need: locality, county, elevation
# group, elevation, mean sequencing depth, callable fraction, heterozygosity,
# and two measures of F_ROH.
#
# The values are read from the outputs that compute them, and nothing is
# recalculated here, so this table cannot disagree with its sources:
#   mean_depth          depth_bounds_per_individual.sh, outputs/depth/depth_bounds.tsv
#   het, callable_fraction
#                       callable_sites_and_heterozygosity.sh, outputs/callable/heterozygosity.tsv
#                       (het is heterozygous genotypes per callable base)
#   county, elevation_group
#                       population_group_files.sh, outputs/pops/pop_county.txt and pop_elevation.txt
#   elev_m              the locality elevation file, ELEV_TSV
#   F_ROH, F_ROH_all_runs
#                       runs_of_homozygosity.sh, roh_summary.tsv. F_ROH is the paper's
#                       measure and the one Figure 2d plots: the summed length of runs of
#                       at least 100 kb and quality at least MINQUAL in the masked
#                       analysis, over the length of the analysed autosomes (the
#                       denominator of the whole-autosome rows). Shorter runs mostly
#                       reflect background linkage. F_ROH_all_runs counts runs of every length over the
#                       individual's callable span.
#
# psmc_trajectories_and_diagnostics.py, package_paper_data.R, and the figure
# scripts read the result.
#
# Usage: per_individual_table.py [OUTFILE] [ROH_SUMMARY]

import csv
import os
import sys

BASE = os.environ.get("BASE", "..")
INPUTS = os.environ.get("INPUTS", "inputs")
OUT = sys.argv[1] if len(sys.argv) > 1 else f"{BASE}/outputs/figure_data/per_individual.tsv"
ROH = sys.argv[2] if len(sys.argv) > 2 else f"{BASE}/outputs/roh/roh_summary.tsv"
META = os.environ.get("META", f"{BASE}/Euphydryas_metadata_vcf_order.csv")
KEEP = os.environ.get("KEEP", f"{BASE}/outputs/quino_keep.txt")
DEPTH = os.environ.get("DEPTH", f"{BASE}/outputs/depth/depth_bounds.tsv")
HET = os.environ.get("HET", f"{BASE}/outputs/callable/heterozygosity.tsv")
POPS = os.environ.get("POPS", f"{BASE}/outputs/pops")
ELEV_TSV = os.environ.get("ELEV_TSV", f"{INPUTS}/locality_elevations.tsv")

for f in (META, KEEP, DEPTH, HET, ROH, ELEV_TSV,
          f"{POPS}/pop_county.txt", f"{POPS}/pop_elevation.txt"):
    if not os.path.exists(f):
        sys.exit(f"ERROR: missing {f}")


def tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


keep = [l.strip() for l in open(KEEP) if l.strip()]
with open(META, newline="", encoding="utf-8-sig") as fh:
    meta = {r["sample"].strip(): r for r in csv.DictReader(fh)}
depth = {r["sample"]: r for r in tsv(DEPTH)}
het = {r["sample"]: r for r in tsv(HET)}
county = dict(l.split()[:2] for l in open(f"{POPS}/pop_county.txt") if l.strip())
egroup = dict(l.split()[:2] for l in open(f"{POPS}/pop_elevation.txt") if l.strip())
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
