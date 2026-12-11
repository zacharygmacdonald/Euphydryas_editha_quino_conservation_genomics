#!/usr/bin/env python3
# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize and format this script.
# ============================================================
#  pixy_genomewide_summaries.py. Genome-wide values from the per-chromosome pixy output of pixy_diversity_divergence.sh.
# WHY NOT AVERAGE THE WINDOWS. Every statistic here is a ratio, and windows
# differ in how many callable sites they hold, so the mean of the window
# values is not the genome-wide value. Numerators and denominators are summed
# across windows and chromosomes and divided once, which is what pixy's
# component columns exist for.
#   pi and dxy   sum count_diffs, sum count_comparisons, divide
#   FST          sum wc_fst_a, wc_fst_b, wc_fst_c, then a / (a + b + c)
#   Tajima's D   sum raw_pi and raw_watterson_theta, sum the components, and
#                recompute the standard deviation once for the whole total
# TAJIMA'S D IS NOT AVERAGED ACROSS WINDOWS. It has a summable numerator and
# denominator: per window, pixy reports raw_pi,
# raw_watterson_theta, and tajima_d_stdev, and D is exactly
# (raw_pi - raw_watterson_theta) / tajima_d_stdev. This script checks that
# identity on every window it reads, and stops if it does not hold.
# THE STANDARD DEVIATION is Tajima's, a function of the number of sequences
# sampled and the number of segregating sites. pixy's tajima_d_components
# column carries the two quantities needed: nsum, the summed number of called
# alleles over sites, and mut, the number of segregating sites. The mean
# number of called alleles is nsum / no_sites, and the totals are summed
# before the formula is applied once. Applying the same function to each
# window reproduces pixy's own standard deviation to within about 0.005%,
# which the script reports as a check on itself.
# COLUMNS ARE FOUND BY NAME, never by position. The FST components happen to
# sit in columns 8 to 10 in pixy 2.2.4, but that is not assumed. Note that
# equal totals at two window sizes would not prove the columns were read
# correctly, since both would be wrong in the same way.
# NO COLUMN COUNTING SNPs IS USED. The no_snps column of the FST output was
# wrong in pixy 2.2.3; 09 requires 2.2.4 or newer, and nothing here reads it.
# EQUAL SAMPLE SIZE. Tajima's D depends on how many sequences were sampled,
# and the elevation groups are 13 against 46, so 08 also writes replicates of
# 13 against 13. Their D values are reported individually and as a mean with
# a standard deviation across replicates, beside the full comparison.
# Run directly: python3 pixy_genomewide_summaries.py [PIXYDIR] [OUTDIR]
# ============================================================

import math
import os
import sys
from collections import defaultdict
BASE = os.environ.get("BASE", "..")
PIXY = sys.argv[1] if len(sys.argv) > 1 else f"{BASE}/outputs/pixy"
OUT = sys.argv[2] if len(sys.argv) > 2 else f"{PIXY}/genome_wide"
MAX_STDEV_DIFF = 1e-3      # largest relative difference tolerated against pixy's own value


def read(path):
    """A pixy table as a list of dictionaries, keyed by column name."""
    with open(path) as f:
        head = f.readline().rstrip("\n").split("\t")
        for line in f:
            x = line.rstrip("\n").split("\t")
            if len(x) != len(head):
                sys.exit(f"ERROR: {path} has a row with {len(x)} fields, header has {len(head)}")
            yield dict(zip(head, x))


def num(v):
    """A pixy numeric field, or None where pixy wrote NA."""
    if v in ("NA", "nan", ""):
        return None
    return float(v)


def tajima_stdev(n_bar, S):
    """Tajima's standard deviation for n sequences and S segregating sites."""
    n = int(round(n_bar))
    if n < 3 or S <= 0:
        return None
    a1 = sum(1.0 / i for i in range(1, n))
    a2 = sum(1.0 / (i * i) for i in range(1, n))
    b1 = (n + 1) / (3 * (n - 1))
    b2 = 2 * (n * n + n + 3) / (9 * n * (n - 1))
    c1 = b1 - 1 / a1
    c2 = b2 - (n + 2) / (a1 * n) + a2 / (a1 * a1)
    e1 = c1 / a1
    e2 = c2 / (a1 * a1 + a2)
    var = e1 * S + e2 * S * (S - 1)
    return math.sqrt(var) if var > 0 else None


def files(d, stat):
    return sorted(f for f in os.listdir(d) if f.endswith(f"_{stat}.txt"))


def summarise_set(d, name, out):
    lines = []
    report = []

    # --- pi, and dxy, from summed differences over summed comparisons
    for stat, keyf in (("pi", lambda r: (r["pop"],)), ("dxy", lambda r: (r["pop1"], r["pop2"]))):
        fs = files(d, stat)
        if not fs:
            continue
        diffs, comps, sites = defaultdict(float), defaultdict(float), defaultdict(float)
        for fn in fs:
            for r in read(os.path.join(d, fn)):
                c = num(r["count_comparisons"])
                if c is None or c <= 0:
                    continue
                k = keyf(r)
                diffs[k] += num(r["count_diffs"]) or 0.0
                comps[k] += c
                sites[k] += num(r["no_sites"]) or 0.0
        rows = [(k, diffs[k] / comps[k], sites[k]) for k in sorted(diffs)]
        with open(f"{out}/{name}_{stat}.tsv", "w") as f:
            f.write("\t".join(["pop"] if stat == "pi" else ["pop1", "pop2"]) + f"\t{stat}\tcallable_sites\n")
            for k, v, s in rows:
                f.write("\t".join(k) + f"\t{v:.8f}\t{s:.0f}\n")
        report.append(f"  {stat}: " + ", ".join(f"{'/'.join(k)} {v:.6f}" for k, v, _ in rows[:6])
                      + (f", and {len(rows) - 6} more" if len(rows) > 6 else ""))

    # --- FST, from summed Weir and Cockerham components
    if files(d, "fst"):
        a, b, c, w = defaultdict(float), defaultdict(float), defaultdict(float), defaultdict(int)
        for fn in files(d, "fst"):
            for r in read(os.path.join(d, fn)):
                va, vb, vc = num(r["wc_fst_a"]), num(r["wc_fst_b"]), num(r["wc_fst_c"])
                if None in (va, vb, vc):
                    continue
                k = (r["pop1"], r["pop2"])
                a[k] += va; b[k] += vb; c[k] += vc; w[k] += 1
        with open(f"{out}/{name}_fst.tsv", "w") as f:
            f.write("pop1\tpop2\tfst_weighted\tsum_a\tsum_b\tsum_c\twindows\n")
            for k in sorted(a):
                tot = a[k] + b[k] + c[k]
                if tot == 0:
                    continue
                f.write(f"{k[0]}\t{k[1]}\t{a[k] / tot:.6f}\t{a[k]:.4f}\t{b[k]:.4f}\t{c[k]:.4f}\t{w[k]}\n")
        report.append("  fst: " + ", ".join(
            f"{k[0]}/{k[1]} {a[k] / (a[k] + b[k] + c[k]):.4f}" for k in sorted(a)[:6]
            if (a[k] + b[k] + c[k]) != 0))

    # --- Tajima's D, from summed raw values and summed components
    taj = {}
    if files(d, "tajima_d"):
        rp, rw, nsum, nsites, mut, nwin, dsum = (defaultdict(float) for _ in range(7))
        worst = 0.0
        for fn in files(d, "tajima_d"):
            for r in read(os.path.join(d, fn)):
                D, pi_, th, sd = (num(r["tajima_d"]), num(r["raw_pi"]),
                                  num(r["raw_watterson_theta"]), num(r["tajima_d_stdev"]))
                if None in (D, pi_, th, sd) or sd == 0:
                    continue
                # pixy's own definition, checked on every window
                if abs((pi_ - th) / sd - D) > 1e-6:
                    sys.exit(f"ERROR: in {fn}, D is not (raw_pi - raw_watterson_theta) / stdev")
                comp = dict(kv.split("=") for kv in r["tajima_d_components"].split(","))
                p = r["pop"]
                rp[p] += pi_; rw[p] += th; dsum[p] += D; nwin[p] += 1
                nsum[p] += float(comp["nsum"]); mut[p] += float(comp["mut"])
                nsites[p] += num(r["no_sites"]) or 0.0
                # self-check: the same formula on this window alone
                own = tajima_stdev((float(comp["nsum"]) / (num(r["no_sites"]) or 1)), float(comp["mut"]))
                if own:
                    worst = max(worst, abs(own - sd) / sd)
        # Watterson's theta is already summed here as rw, because Tajima's D is
        # built from it. Writing it out costs nothing and saves a second pass
        # over the window files. It is reported per site, dividing the summed
        # raw value by the summed callable sites, which is the same summing
        # rule used for D itself and never a mean of per-window values.
        # raw_pi is written beside it so the two are on the same denominator:
        # the pi file uses pixy's own count_diffs and count_comparisons, and
        # the two routes should agree closely.
        with open(f"{out}/{name}_tajima.tsv", "w") as f:
            f.write("pop\ttajima_d_summed\ttajima_d_window_mean\twindows\tsegregating_sites"
                    "\tmean_alleles\twatterson_theta\tpi_from_tajima_input\tsites\n")
            for p in sorted(rp):
                n_bar = nsum[p] / nsites[p] if nsites[p] else 0
                sd = tajima_stdev(n_bar, mut[p])
                taj[p] = (rp[p] - rw[p]) / sd if sd else float("nan")
                thw = rw[p] / nsites[p] if nsites[p] else float("nan")
                pis = rp[p] / nsites[p] if nsites[p] else float("nan")
                f.write(f"{p}\t{taj[p]:.6f}\t{dsum[p] / nwin[p]:.6f}\t{nwin[p]}\t{mut[p]:.0f}"
                        f"\t{n_bar:.2f}\t{thw:.8f}\t{pis:.8f}\t{nsites[p]:.0f}\n")
        report.append("  tajima_d (summed, then window mean): " + ", ".join(
            f"{p} {taj[p]:.4f} vs {dsum[p] / nwin[p]:.4f}" for p in sorted(taj)[:6]))
        report.append(f"  standard deviation recomputed from components differs from pixy's by at most {worst:.2e}")
        if worst > MAX_STDEV_DIFF:
            sys.exit(f"ERROR: recomputed Tajima standard deviation differs from pixy's by {worst:.2e}")
    return report, taj


def main():
    if not os.path.isdir(PIXY):
        sys.exit(f"ERROR: missing {PIXY}")
    sets = sorted(d for d in os.listdir(PIXY) if d.endswith("kb") and os.path.isdir(f"{PIXY}/{d}"))
    if not sets:
        sys.exit(f"ERROR: no <grouping>_<window>kb directories in {PIXY}; has pixy_diversity_divergence.sh finished?")
    os.makedirs(OUT, exist_ok=True)
    equal = defaultdict(dict)
    for s in sets:
        d = f"{PIXY}/{s}"
        if not any(files(d, st) for st in ("pi", "dxy", "fst", "tajima_d")):
            sys.exit(f"ERROR: {d} holds no pixy tables")
        print(f"\n=== {s} ===")
        report, taj = summarise_set(d, s, OUT)
        for line in report:
            print(line)
        if s.startswith("elev_equal_rep"):
            window = s.split("_")[-1]
            for p, v in taj.items():
                equal[window].setdefault(p, []).append(v)

    # Equal-sample-size replicates, beside the full comparison
    if equal:
        print("\n=== Tajima's D at equal sample size ===")
        with open(f"{OUT}/tajima_equal_n.tsv", "w") as f:
            f.write("window\tpop\treplicates\tmean_tajima_d\tsd_tajima_d\tvalues\n")
            for window in sorted(equal):
                for p, vs in sorted(equal[window].items()):
                    m = sum(vs) / len(vs)
                    sd = (sum((v - m) ** 2 for v in vs) / (len(vs) - 1)) ** 0.5 if len(vs) > 1 else 0.0
                    f.write(f"{window}\t{p}\t{len(vs)}\t{m:.6f}\t{sd:.6f}\t" +
                            ",".join(f"{v:.6f}" for v in vs) + "\n")
                    print(f"  {window} {p}: mean {m:.4f}, sd {sd:.4f} over {len(vs)} replicates")
    print(f"\nWrote genome-wide tables to {OUT}")


if __name__ == "__main__":
    main()
