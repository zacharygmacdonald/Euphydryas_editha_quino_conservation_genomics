#!/usr/bin/env python3
# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize and format this script.
# ============================================================
#  tajima_d_block_bootstrap.py. Group-level diversity with confidence intervals, for plotting.
# WHY A SEPARATE SCRIPT. pixy_genomewide_summaries.py reports genome-wide point estimates. A figure
# needs an interval around each one, and the interval has to respect the fact
# that neighbouring windows are not independent: they share ancestry, so
# treating 10 kb windows as independent draws would give intervals far too
# narrow. The blocks here are 1 Mb, which is roughly twenty times the distance
# over which linkage disequilibrium decays to background in this data, 53 kb.
# THE STATISTICS ARE REBUILT FROM COMPONENTS, NOT AVERAGED. Nucleotide
# diversity is the total number of differences over the total number of
# comparisons, and Tajima's D is recomputed from the pooled count of
# segregating sites and the mean sample size. Averaging per-window values of
# either would give the wrong answer, and for Tajima's D it would also give a
# different answer at 10 kb than at 20 kb. This is the same treatment pixy_genomewide_summaries.py
# applies, for the same reason.
# TAJIMA'S D DEPENDS ON SAMPLE SIZE through its variance constants, so groups
# of different size are not directly comparable. Nucleotide diversity does not
# have that problem: it is unbiased whatever the sample size, and subsampling
# changes only its precision. Where equal sample size rows are present they
# come from pixy run on actual subsamples rather than from projection.
# Usage: tajima_d_block_bootstrap.py [OUTDIR]
# ============================================================

import glob
import math
import os
import random
import sys
from collections import defaultdict
BASE = os.environ.get("BASE", "..")
PIXY = f"{BASE}/outputs/pixy"
OUT = sys.argv[1] if len(sys.argv) > 1 else f"{BASE}/outputs/figure_data"
BLOCK = int(os.environ.get("BLOCK", "1000000"))
NBOOT = int(os.environ.get("NBOOT", "1000"))
SEED = int(os.environ.get("SEED", "1"))

### group label -> (pixy directory, population name inside it, n)
GROUPS = [
    ("Riverside",      "county_10kb",        "Riverside",    30),
    ("San Diego",      "county_10kb",        "SanDiego",     29),
    ("Riverside High", "elevation_10kb",     "high",         13),
    ("Riverside Low",  "riverside_low_10kb", "RiversideLow", 17),
]


def tajima_stdev(n, S):
    """The denominator of Tajima's D, from his 1989 constants."""
    if n < 3 or S <= 0:
        return float("nan")
    a1 = sum(1.0 / i for i in range(1, n))
    a2 = sum(1.0 / (i * i) for i in range(1, n))
    b1 = (n + 1) / (3 * (n - 1))
    b2 = 2 * (n * n + n + 3) / (9 * n * (n - 1))
    c1 = b1 - 1 / a1
    c2 = b2 - (n + 2) / (a1 * n) + a2 / (a1 * a1)
    e1 = c1 / a1
    e2 = c2 / (a1 * a1 + a2)
    v = e1 * S + e2 * S * (S - 1)
    return math.sqrt(v) if v > 0 else float("nan")


def load_blocks(d, pop):
    """Per 1 Mb block, the component sums both statistics are built from."""
    blocks = defaultdict(lambda: [0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    #                              diffs comps raw_pi raw_theta  nsum  mut
    for f in sorted(glob.glob(f"{PIXY}/{d}/chr*_pi.txt")):
        with open(f) as fh:
            H = {c: i for i, c in enumerate(fh.readline().rstrip("\n").split("\t"))}
            for line in fh:
                p = line.rstrip("\n").split("\t")
                if p[H["pop"]] != pop:
                    continue
                try:
                    dif = float(p[H["count_diffs"]]); cmp_ = float(p[H["count_comparisons"]])
                except ValueError:
                    continue
                key = (p[H["chromosome"]], int(p[H["window_pos_1"]]) // BLOCK)
                b = blocks[key]; b[0] += dif; b[1] += cmp_
    for f in sorted(glob.glob(f"{PIXY}/{d}/chr*_tajima_d.txt")):
        with open(f) as fh:
            H = {c: i for i, c in enumerate(fh.readline().rstrip("\n").split("\t"))}
            for line in fh:
                p = line.rstrip("\n").split("\t")
                if p[H["pop"]] != pop:
                    continue
                comp = dict(kv.split("=") for kv in p[H["tajima_d_components"]].split(",") if "=" in kv)
                try:
                    rp = float(p[H["raw_pi"]]); rt = float(p[H["raw_watterson_theta"]])
                    ns = float(comp.get("nsum", 0)); mu = float(comp.get("mut", 0))
                    ns_sites = float(p[H["no_sites"]])
                except ValueError:
                    continue
                key = (p[H["chromosome"]], int(p[H["window_pos_1"]]) // BLOCK)
                b = blocks[key]; b[2] += rp; b[3] += rt; b[4] += ns; b[5] += mu
                b.append(ns_sites) if False else None
    return list(blocks.values()), blocks


def load_sites(d, pop):
    """Sites with data per block, needed for the mean sample size."""
    sites = defaultdict(float)
    for f in sorted(glob.glob(f"{PIXY}/{d}/chr*_tajima_d.txt")):
        with open(f) as fh:
            H = {c: i for i, c in enumerate(fh.readline().rstrip("\n").split("\t"))}
            for line in fh:
                p = line.rstrip("\n").split("\t")
                if p[H["pop"]] != pop:
                    continue
                try:
                    s = float(p[H["no_sites"]])
                except ValueError:
                    continue
                sites[(p[H["chromosome"]], int(p[H["window_pos_1"]]) // BLOCK)] += s
    return sites


def pi_of(bl):
    d = sum(b[0] for b in bl); c = sum(b[1] for b in bl)
    return d / c if c > 0 else float("nan")


def tajima_of(bl, st):
    rp = sum(b[2] for b in bl); rt = sum(b[3] for b in bl)
    ns = sum(b[4] for b in bl); S = sum(b[5] for b in bl); si = sum(st)
    if si <= 0 or S <= 0:
        return float("nan")
    nbar = int(round(ns / si))
    sd = tajima_stdev(nbar, S)
    return (rp - rt) / sd if sd == sd and sd > 0 else float("nan")


def main():
    os.makedirs(OUT, exist_ok=True)
    rng = random.Random(SEED)
    rows = []
    for label, d, pop, n in GROUPS:
        if not os.path.isdir(f"{PIXY}/{d}"):
            print(f"  skipping {label}: {PIXY}/{d} not present")
            continue
        _, bmap = load_blocks(d, pop)
        smap = load_sites(d, pop)
        keys = sorted(set(bmap) | set(smap))
        bl = [bmap[k] for k in keys]
        st = [smap[k] for k in keys]
        nb = len(keys)
        pi = pi_of(bl); td = tajima_of(bl, st)
        boot_pi = []; boot_td = []
        for _ in range(NBOOT):
            idx = [rng.randrange(nb) for _ in range(nb)]
            bb = [bl[i] for i in idx]; ss = [st[i] for i in idx]
            boot_pi.append(pi_of(bb)); boot_td.append(tajima_of(bb, ss))
        for stat, est, bs in (("pi", pi, boot_pi), ("tajima_d", td, boot_td)):
            good = sorted(x for x in bs if x == x)
            lo = good[int(0.025 * len(good))] if good else float("nan")
            hi = good[int(0.975 * len(good))] if good else float("nan")
            rows.append((label, n, stat, est, lo, hi, "FALSE"))
        print(f"  {label:16s} n={n:2d}  blocks={nb:5d}  pi={pi:.6f}  tajima_d={td:+.4f}")

    ### ---- equal sample size: Riverside Low cut to 13, 20 subsamples ----
    subs = sorted(glob.glob(f"{PIXY}/rivlow_sub*_10kb"))
    if subs:
        print(f"\n  equal sample size: {len(subs)} subsamples of 13 from Riverside Low")
        per = []
        for d in subs:
            nm = os.path.basename(d).replace("_10kb", "")
            _, bmap = load_blocks(nm + "_10kb", "RiversideLowSub")
            smap = load_sites(nm + "_10kb", "RiversideLowSub")
            keys = sorted(set(bmap) | set(smap))
            per.append(([bmap[k] for k in keys], [smap[k] for k in keys], keys))
        nb = len(per[0][2])
        ### the point estimate is the mean across subsamples
        pis = [pi_of(b) for b, _, _ in per]
        tds = [tajima_of(b, s2) for b, s2, _ in per]
        pi_m = sum(pis) / len(pis); td_m = sum(tds) / len(tds)
        ### the interval resamples blocks, the same blocks for every subsample,
        ### and averages across subsamples within each replicate, so it carries
        ### the block variance rather than the spread between subsamples alone
        bp, bt = [], []
        for _ in range(NBOOT):
            idx = [rng.randrange(nb) for _ in range(nb)]
            vp = [pi_of([b[i] for i in idx]) for b, _, _ in per]
            vt = [tajima_of([b[i] for i in idx], [s2[i] for i in idx]) for b, s2, _ in per]
            bp.append(sum(vp) / len(vp))
            gt = [x for x in vt if x == x]
            bt.append(sum(gt) / len(gt) if gt else float("nan"))
        for stat, est, bs in (("pi", pi_m, bp), ("tajima_d", td_m, bt)):
            good = sorted(x for x in bs if x == x)
            lo = good[int(0.025 * len(good))] if good else float("nan")
            hi = good[int(0.975 * len(good))] if good else float("nan")
            rows.append(("Riverside Low", 13, stat, est, lo, hi, "TRUE"))
        print(f"    pi       mean {pi_m:.6f}  across subsamples {min(pis):.6f} to {max(pis):.6f}")
        print(f"    tajima_d mean {td_m:+.4f}  across subsamples {min(tds):+.4f} to {max(tds):+.4f}")

    out = f"{OUT}/group_stats.tsv"
    with open(out + ".tmp", "w") as f:
        f.write("group\tn\tstatistic\testimate\tlower\tupper\tequal_n\n")
        for r in rows:
            f.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]:.8f}\t{r[4]:.8f}\t{r[5]:.8f}\t{r[6]}\n")
    os.replace(out + ".tmp", out)
    print(f"\nWrote {out}: {len(rows)} rows, {NBOOT} bootstrap replicates over {BLOCK//1000} kb blocks")


if __name__ == "__main__":
    main()
