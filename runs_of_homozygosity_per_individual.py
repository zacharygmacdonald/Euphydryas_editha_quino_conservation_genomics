#!/usr/bin/env python3
# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# runs_of_homozygosity_per_individual.py. Per-individual detail for the
# runs of homozygosity (counts and lengths by length class, F_ROH against two
# denominators, and the longest run), and permutation tests of whether the
# pattern is biological or technical.
#
# Inputs:  $OUT_DIR/roh/<sample>.masked.txt (runs_of_homozygosity.sh),
#          $OUT_DIR/depth/depth_bounds.tsv, $OUT_DIR/callable/heterozygosity.tsv,
#          $METADATA (sample metadata), ${REFERENCE}.fai,
#          <repo>/inputs/chromosomes.txt, <repo>/inputs/locality_elevations.tsv,
#          <repo>/inputs/pop_elevation.txt, and <repo>/inputs/pop_county.txt
# Outputs: $OUT_DIR/roh/roh_individual_summary.tsv
# Usage:   python3 runs_of_homozygosity_per_individual.py
#
# runs_of_homozygosity.sh writes one summary row per individual per analysis,
# with three length classes chosen for the genome-wide picture. Reading the
# result at the level of an individual needs more: the locality and county of
# each, the longest run, and whether the individuals with long runs are the
# ones sequenced most deeply. None of that changes the calling, so this is a
# second pass over the runs runs_of_homozygosity.sh found.
#
# The runs used are the masked runs from the main genotype-likelihood
# analysis in $OUT_DIR/roh/, with the quality cutoff of at least 30 (MINQUAL)
# that runs_of_homozygosity.sh applies. The naive runs and the -G30
# genotype-call sensitivity runs are not read here. F_ROH is reported against
# two denominators from that one set of runs: the individual's own callable
# sequence, since a run cannot be found where nothing was called, and the
# total length of the analyzed autosomes, read from the reference index and
# the chromosome list, which is the denominator used in much of the
# literature.
#
# Length classes: 10 to 100 kb, 100 to 500 kb, 500 kb to 1 Mb, and above
# 1 Mb. Long runs mean recent shared ancestry, since recombination breaks
# them up at a rate that depends on how many generations have passed.
#
# The tests are permutation tests, since counts of long runs per individual
# need not be normally distributed.

import csv
import os
import sys
import random
REPO = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.environ.get("DATA_DIR", os.path.join(REPO, "data"))
OUT_DIR = os.environ.get("OUT_DIR", os.path.join(REPO, "results"))
METADATA = os.environ.get("METADATA", os.path.join(DATA_DIR, "sample_metadata.csv"))
REFERENCE = os.environ.get("REFERENCE", os.path.join(DATA_DIR, "reference", "ilEupEdit1.0.hap1.fna"))
ROH = os.path.join(OUT_DIR, "roh")
OUT = os.path.join(ROH, "roh_individual_summary.tsv")
MINQUAL = float(os.environ.get("MINQUAL", "30"))
CHROMS = os.path.join(REPO, "inputs", "chromosomes.txt")
FAI = REFERENCE + ".fai"
NPERM = int(os.environ.get("NPERM", "20000"))
CLASSES = [("10_100kb", 10_000, 100_000), ("100_500kb", 100_000, 500_000),
           ("500kb_1Mb", 500_000, 1_000_000), ("over_1Mb", 1_000_000, float("inf"))]


def load_runs(sample):
    """Runs for one individual, from the masked bcftools output."""
    f = f"{ROH}/{sample}.masked.txt"
    if not os.path.exists(f):
        sys.exit(f"ERROR: missing {f}")
    runs = []
    for line in open(f):
        if not line.startswith("RG"):
            continue
        p = line.rstrip("\n").split("\t")
        if p[1] != sample:
            continue
        if float(p[7]) < MINQUAL:
            continue
        runs.append(int(p[5]))
    return runs


def autosome_length():
    """Total length of the analyzed autosomes: every chromosome in CHROMS but chrZ."""
    acc = set()
    for line in open(CHROMS):
        p = line.rstrip("\r\n").split("\t")
        if len(p) >= 2 and p[0] != "chrZ":
            acc.add(p[1])
    total = 0
    for line in open(FAI):
        p = line.split("\t")
        if p[0] in acc:
            total += int(p[1])
    if not total:
        sys.exit(f"ERROR: no autosome lengths found in {FAI}")
    return total


def main():
    GENOME = autosome_length()
    print(f"analyzed autosome length: {GENOME:,} bp")
    with open(METADATA, newline="") as f:
        meta = {r["sample"].strip(): r for r in csv.DictReader(f)}
    elev = {}
    for line in open(f"{REPO}/inputs/locality_elevations.tsv"):
        p = line.rstrip("\n").split("\t")
        if len(p) >= 2:
            try:
                elev[p[0].strip()] = float(p[1])
            except ValueError:
                pass
    depth, callable_bp, callable_frac = {}, {}, {}
    for i, line in enumerate(open(f"{OUT_DIR}/depth/depth_bounds.tsv")):
        if i:
            p = line.split("\t"); depth[p[0]] = float(p[2])
    for i, line in enumerate(open(f"{OUT_DIR}/callable/heterozygosity.tsv")):
        if i:
            p = line.split("\t")
            callable_bp[p[0]] = int(p[1]); callable_frac[p[0]] = float(p[6])
    group = {}
    for name, f in (("elevation", "pop_elevation.txt"), ("county", "pop_county.txt")):
        group[name] = {}
        for line in open(f"{REPO}/inputs/{f}"):
            s, g = line.split()
            group[name][s] = g

    samples = sorted(callable_bp)
    rows = []
    for s in samples:
        runs = load_runs(s)
        loc = meta[s]["location_ID"].strip()
        row = {
            "sample": s,
            "location_ID": loc,
            "county": group["county"].get(s, "NA"),
            "elevation_group": group["elevation"].get(s, "NA"),
            "elevation_m": f"{elev.get(loc, float('nan')):.1f}",
            "mean_depth": f"{depth[s]:.2f}",
            "callable_fraction": f"{callable_frac[s]:.4f}",
            "callable_bp": callable_bp[s],
            "n_runs": len(runs),
            "total_roh_bp": sum(runs),
            "F_ROH_callable": f"{sum(runs) / callable_bp[s]:.6f}",
            "F_ROH_genome": f"{sum(runs) / GENOME:.6f}",
            "longest_run_bp": max(runs) if runs else 0,
        }
        for name, lo, hi in CLASSES:
            sel = [r for r in runs if lo <= r < hi]
            row[f"n_{name}"] = len(sel)
            row[f"bp_{name}"] = sum(sel)
        rows.append(row)

    hdr = list(rows[0])
    tmp = OUT + ".tmp"
    with open(tmp, "w") as f:
        f.write("\t".join(hdr) + "\n")
        for r in rows:
            f.write("\t".join(str(r[h]) for h in hdr) + "\n")
    os.replace(tmp, OUT)
    print(f"Wrote {OUT}: {len(rows)} individuals, {len(hdr)} columns")

    ### Individuals carrying long runs
    longs = [r for r in rows if r["n_100_500kb"] + r["n_500kb_1Mb"] + r["n_over_1Mb"] > 0]
    print(f"\nIndividuals carrying at least one run of 100 kb or more: "
          f"{len(longs)} of {len(rows)}")
    print(f"{'sample':24s} {'locality':8s} {'county':10s} {'elev grp':8s} "
          f"{'elev m':>7s} {'depth':>6s} {'n>=100kb':>8s} {'bp>=100kb':>10s} {'longest':>9s}")
    for r in sorted(longs, key=lambda x: -(x["bp_100_500kb"] + x["bp_500kb_1Mb"] + x["bp_over_1Mb"])):
        n = r["n_100_500kb"] + r["n_500kb_1Mb"] + r["n_over_1Mb"]
        bp = r["bp_100_500kb"] + r["bp_500kb_1Mb"] + r["bp_over_1Mb"]
        print(f"{r['sample']:24s} {r['location_ID']:8s} {r['county']:10s} "
              f"{r['elevation_group']:8s} {float(r['elevation_m']):7.0f} "
              f"{float(r['mean_depth']):6.1f} {n:8d} {bp:10,d} {r['longest_run_bp']:9,d}")

    ### Permutation tests
    rng = random.Random(1)

    def perm_diff(values, labels, nperm=NPERM):
        """Difference in means between the two labels, with a permutation p."""
        lv = sorted(set(labels))
        a = [v for v, l in zip(values, labels) if l == lv[0]]
        b = [v for v, l in zip(values, labels) if l == lv[1]]
        obs = sum(a) / len(a) - sum(b) / len(b)
        pool = list(values); cnt = 0
        for _ in range(nperm):
            rng.shuffle(pool)
            aa = pool[:len(a)]; bb = pool[len(a):]
            if abs(sum(aa) / len(aa) - sum(bb) / len(bb)) >= abs(obs):
                cnt += 1
        return lv, sum(a) / len(a), sum(b) / len(b), obs, (cnt + 1) / (nperm + 1)

    def corr(x, y):
        n = len(x); mx = sum(x) / n; my = sum(y) / n
        sx = sum((v - mx) ** 2 for v in x) ** 0.5
        sy = sum((v - my) ** 2 for v in y) ** 0.5
        if sx == 0 or sy == 0:
            return float("nan")
        return sum((a - mx) * (b - my) for a, b in zip(x, y)) / (sx * sy)

    def perm_corr(x, y, nperm=NPERM):
        obs = corr(x, y); pool = list(y); cnt = 0
        for _ in range(nperm):
            rng.shuffle(pool)
            if abs(corr(x, pool)) >= abs(obs):
                cnt += 1
        return obs, (cnt + 1) / (nperm + 1)

    def resid(y, x):
        n = len(x); mx = sum(x) / n; my = sum(y) / n
        sxx = sum((v - mx) ** 2 for v in x)
        b = sum((a - mx) * (c - my) for a, c in zip(x, y)) / sxx if sxx else 0.0
        a0 = my - b * mx
        return [c - (a0 + b * v) for v, c in zip(x, y)]

    nlong = [r["n_100_500kb"] + r["n_500kb_1Mb"] + r["n_over_1Mb"] for r in rows]
    bplong = [r["bp_100_500kb"] + r["bp_500kb_1Mb"] + r["bp_over_1Mb"] for r in rows]
    froh = [float(r["F_ROH_callable"]) for r in rows]
    nruns = [r["n_runs"] for r in rows]
    dep = [float(r["mean_depth"]) for r in rows]
    cf = [float(r["callable_fraction"]) for r in rows]
    cty = [r["county"] for r in rows]
    elv = [r["elevation_group"] for r in rows]

    print("\nLong-run burden by county and by elevation")
    for gname, labels in (("county", cty), ("elevation", elv)):
        for vname, vals in (("number of runs >=100 kb", nlong),
                            ("total bp in runs >=100 kb", bplong)):
            lv, ma, mb, obs, p = perm_diff(vals, labels)
            print(f"  {vname:26s} by {gname:9s}: {lv[0]} {ma:12,.1f} vs {lv[1]} {mb:12,.1f}   p = {p:.4f}")

    print("\nCorrelation with mean depth and callable fraction")
    for vname, vals in (("number of runs (all)", nruns),
                        ("number of runs >=100 kb", nlong),
                        ("F_ROH on callable sequence", froh)):
        for cname, cvals in (("mean depth", dep), ("callable fraction", cf)):
            r_, p = perm_corr(vals, cvals)
            print(f"  {vname:26s} against {cname:18s}: r = {r_:+.3f}   p = {p:.4f}")

    print("\nGroup differences after removing mean depth")
    for gname, labels in (("county", cty), ("elevation", elv)):
        for vname, vals in (("number of runs >=100 kb", nlong),
                            ("F_ROH on callable sequence", froh)):
            rv = resid(vals, dep)
            lv, ma, mb, obs, p = perm_diff(rv, labels)
            print(f"  {vname:26s} by {gname:9s}, depth removed: difference {obs:+.4g}   p = {p:.4f}")


if __name__ == "__main__":
    main()
