#!/usr/bin/env python3
# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize and format this script.
"""
psmc_trajectories_and_diagnostics.py. Parses the PSMC output files into three tables.

WHY THIS EXISTS, AND WHY IT IS NOT IN THE PACKAGING SCRIPT. PSMC writes an
iteration log, not a result. Turning it into a trajectory means choosing the
final EM block, reading the scaling out of it, and knowing which RS field is
which. That is analysis, so it belongs in one script that can be checked,
rather than being repeated wherever a trajectory is needed.

WHAT THE RECOMBINATION COUNT IS FOR. PSMC's estimate in an interval is only as
good as the number of recombination events that fall in it. The recent
intervals typically hold very few, and their size estimates swing wildly as a
result: in these runs the first interval gives an effective size an order of
magnitude above the rest, which is an artefact of having almost no events
behind it, not a population explosion. The usual remedy is to trim intervals
below an event threshold. Choosing that threshold needs the event counts, so
they are computed here:

    events in interval k  =  sum_{l != k} A_kl  x  n_recomb

where the first factor is the sixth field of the RS line, the expected share of
transitions out of that interval, and n_recomb is the total number of
recombination events the final EM step inferred, from the MM line of the same
block. The product is the number of events behind that interval.

WHAT THE METHODS SHOULD REPORT. The -r given to PSMC is a starting value for
theta/rho, not a result. The fitted ratio is theta/rho from the TR line of the
final block, and that is what is written here, per individual per -r.

Usage: psmc_trajectories_and_diagnostics.py [PSMCDIR] [OUTDIR]
"""
import sys, os, re, glob, csv
from statistics import median
BASE = os.environ.get("BASE", "..")
INPUTS = os.environ.get("INPUTS", "inputs")
PSMCDIR = sys.argv[1] if len(sys.argv) > 1 else f"{BASE}/outputs/psmc"
OUT = sys.argv[2] if len(sys.argv) > 2 else f"{BASE}/outputs/checks"

MU = 2.9e-9          # per base per generation, from scaling_decisions.tsv
BIN = 100            # psmcfa bin size

dec = f"{INPUTS}/scaling_decisions.tsv"
if os.path.exists(dec):
    with open(dec) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["parameter"] == "mutation_rate_per_base_per_generation" and r["role"] == "main":
                MU = float(r["value"])
            if r["parameter"] == "psmcfa_bin_bp" and r["role"] == "main":
                BIN = int(float(r["value"]))


def parse(path):
    """Return (per-interval rows, per-individual summary) for one .psmc file."""
    ln = open(path, errors="replace").read().split("\n")
    ends = [i for i, x in enumerate(ln) if x.startswith("//")]
    if not ends:
        raise ValueError(f"no iteration blocks in {path}")

    ### The header records what was asked for; the blocks record what was done.
    want = None
    for x in ln[:ends[0]]:
        m = re.search(r"n_iterations:\s*(\d+)", x)
        if m:
            want = int(m.group(1))

    ### Each block is terminated by //, so the converged fit is the text before
    ### the last marker, not after it.
    start = ends[-2] + 1 if len(ends) >= 2 else 0
    blk = ln[start:ends[-1]]

    def one(prefix):
        v = [x for x in blk if x.startswith(prefix)]
        return v[0] if v else None

    tr, mm, rd, lk = one("TR\t"), one("MM\t"), one("RD\t"), one("LK\t")
    rs = [x.split("\t") for x in blk if x.startswith("RS\t")]
    if tr is None or not rs:
        raise ValueError(f"no TR or RS lines in the final block of {path}")

    theta, rho = (float(v) for v in tr.split("\t")[1:3])
    n_recomb = None
    if mm:
        m = re.search(r"n_recomb:\s*([0-9.eE+-]+)", mm)
        if m:
            n_recomb = float(m.group(1))
    if n_recomb is None:
        raise ValueError(f"no n_recomb on the MM line of the final block of {path}")

    did = int(rd.split("\t")[1]) if rd else None
    loglik = float(lk.split("\t")[1]) if lk else None
    N0 = theta / (4 * MU) / BIN

    rows = []
    for f in rs:
        ### RS: k, t_k, lambda_k, pi_k, sum_{l!=k}A_kl, A_kk
        k = int(f[1]); t = float(f[2]); lam = float(f[3])
        sum_a = float(f[5]) if len(f) > 5 else float("nan")
        rows.append(dict(k=k, t_scaled=t, lambda_=lam, sum_A=sum_a,
                         recomb=sum_a * n_recomb,
                         generations=2 * N0 * t, Ne=N0 * lam))
    summary = dict(theta=theta, rho=rho,
                   theta_rho_ratio=(theta / rho if rho else float("nan")),
                   n_recomb=n_recomb, N0=N0,
                   em_iterations=did, em_requested=want, loglik=loglik,
                   intervals=len(rows), blocks=len(ends))
    return rows, summary


files = sorted(glob.glob(os.path.join(PSMCDIR, "*.r*.psmc")))
files = [f for f in files if "unfitted" not in os.path.basename(f)]
if not files:
    sys.exit(f"ERROR: no .psmc files under {PSMCDIR}")

intervals, per_ind = [], []
for f in files:
    b = os.path.basename(f)
    samp = re.sub(r"\.r[0-9.]+\.psmc$", "", b)
    r = re.sub(r"^.*\.r([0-9.]+)\.psmc$", r"\1", b)
    try:
        rows, s = parse(f)
    except ValueError as e:
        sys.exit(f"ERROR: {e}")
    for row in rows:
        row.update(sample=samp, r=r)
        intervals.append(row)
    s.update(sample=samp, r=r)
    per_ind.append(s)

os.makedirs(OUT, exist_ok=True)

icols = ["sample", "r", "k", "t_scaled", "lambda_", "sum_A", "recomb", "generations", "Ne"]
with open(f"{OUT}/psmc_intervals.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=icols, delimiter="\t", lineterminator="\n",
                       extrasaction="ignore")
    w.writeheader()
    for row in intervals:
        w.writerow({c: (f"{row[c]:.10g}" if isinstance(row[c], float) else row[c]) for c in icols})

pcols = ["sample", "r", "theta", "rho", "theta_rho_ratio", "n_recomb", "N0",
         "em_iterations", "em_requested", "loglik", "intervals", "blocks"]
with open(f"{OUT}/psmc_per_individual.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=pcols, delimiter="\t", lineterminator="\n",
                       extrasaction="ignore")
    w.writeheader()
    for s in sorted(per_ind, key=lambda z: (z["r"], z["sample"])):
        w.writerow({c: (f"{s[c]:.10g}" if isinstance(s[c], float) else s[c]) for c in pcols})

### ---- the diagnostic the trimming threshold is chosen from ----
by_r = {}
for row in intervals:
    by_r.setdefault(row["r"], {}).setdefault(row["k"], []).append(row)

with open(f"{OUT}/psmc_interval_diagnostics.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["r", "k", "genomes", "recomb_median", "recomb_min", "recomb_max",
                "Ne_median", "Ne_min", "Ne_max", "generations_median"])
    for r in sorted(by_r):
        for k in sorted(by_r[r]):
            g = by_r[r][k]
            rec = [x["recomb"] for x in g]
            ne = [x["Ne"] for x in g]
            gen = [x["generations"] for x in g]
            w.writerow([r, k, len(g),
                        f"{median(rec):.1f}", f"{min(rec):.1f}", f"{max(rec):.1f}",
                        f"{median(ne):.0f}", f"{min(ne):.0f}", f"{max(ne):.0f}",
                        f"{median(gen):.0f}"])

### ---- is the recent decline real? ----
### PSMC's recent intervals rest on very few recombination events, and low
### coverage inflates heterozygosity calls, which PSMC reads as a larger
### population. Both push the recent end around. The test is whether the
### recent size tracks sequencing depth across genomes: if it does, the shape
### at the recent end is being driven by coverage rather than by history.
depth = {}
for cand in (f"{BASE}/outputs/checks/per_individual_depth_het.tsv",
             f"{BASE}/outputs/figure_data/per_individual.tsv"):
    if not os.path.exists(cand):
        continue
    with open(cand) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r.get("mean_depth"):
                depth[r["sample"]] = float(r["mean_depth"])
    if depth:
        break

THRESH = (1000, 3000, 10000)

def pearson(x, y):
    n = len(x)
    if n < 3:
        return float("nan")
    mx, my = sum(x) / n, sum(y) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    sxx = sum((a - mx) ** 2 for a in x)
    syy = sum((b - my) ** 2 for b in y)
    return sxy / (sxx * syy) ** 0.5 if sxx > 0 and syy > 0 else float("nan")

gd = []
for s in per_ind:
    g = sorted([x for x in intervals if x["sample"] == s["sample"] and x["r"] == s["r"]],
               key=lambda z: z["k"])
    row = dict(sample=s["sample"], r=s["r"], mean_depth=depth.get(s["sample"], float("nan")))
    for t in THRESH:
        hit = next((x for x in g if x["recomb"] > t), None)
        row[f"gen_first_{t}"] = hit["generations"] if hit else float("nan")
        row[f"k_first_{t}"] = hit["k"] if hit else float("nan")
    ### The peak has to be taken over the intervals that are actually supported.
    ### The largest Ne in any of these fits is the first interval, which rests
    ### on a few hundred events and sits an order of magnitude above the rest;
    ### taking that as the peak would make every ratio a comparison against an
    ### artefact. The peak is therefore the largest Ne among intervals clearing
    ### the same 3000-event bar used for the recent end, so both ends of the
    ### ratio are held to one standard.
    ok = [x for x in g if x["recomb"] > 3000]
    if not ok:
        row["peak_Ne"] = row["peak_generations"] = float("nan")
        row["recent_Ne"] = row["recent_generations"] = row["recent_over_peak"] = float("nan")
        gd.append(row)
        continue
    pk = max(ok, key=lambda z: z["Ne"])
    row["peak_Ne"] = pk["Ne"]; row["peak_generations"] = pk["generations"]
    rec = next((x for x in ok), None)
    row["recent_Ne"] = rec["Ne"] if rec else float("nan")
    row["recent_generations"] = rec["generations"] if rec else float("nan")
    row["recent_over_peak"] = (rec["Ne"] / pk["Ne"]) if rec and pk["Ne"] else float("nan")
    gd.append(row)

gcols = (["sample", "r", "mean_depth"]
         + [f"{a}_{t}" for t in THRESH for a in ("k_first", "gen_first")]
         + ["peak_Ne", "peak_generations", "recent_Ne", "recent_generations", "recent_over_peak"])
with open(f"{OUT}/psmc_genome_diagnostics.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=gcols, delimiter="\t", lineterminator="\n",
                       extrasaction="ignore")
    w.writeheader()
    for row in sorted(gd, key=lambda z: (z["r"], z["sample"])):
        w.writerow({c: (f"{row[c]:.6g}" if isinstance(row[c], float) else row[c]) for c in gcols})

### the correlations, per -r, written so the verdict can be checked
with open(f"{OUT}/psmc_depth_correlation.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["r", "genomes", "r_recent_Ne_vs_depth", "r_recent_over_peak_vs_depth",
                "depth_min", "depth_max", "recent_over_peak_median"])
    for r in sorted(set(z["r"] for z in gd)):
        g = [z for z in gd if z["r"] == r and z["mean_depth"] == z["mean_depth"]
             and z["recent_Ne"] == z["recent_Ne"]]
        if len(g) < 3:
            continue
        d = [z["mean_depth"] for z in g]
        c1 = pearson([z["recent_Ne"] for z in g], d)
        c2 = pearson([z["recent_over_peak"] for z in g], d)
        w.writerow([r, len(g), f"{c1:+.4f}", f"{c2:+.4f}",
                    f"{min(d):.1f}", f"{max(d):.1f}",
                    f"{median([z['recent_over_peak'] for z in g]):.4f}"])
        print(f"\n-r {r}: across {len(g)} genomes, depth {min(d):.0f}x to {max(d):.0f}x")
        print(f"        recent Ne against depth:            r = {c1:+.3f}")
        print(f"        recent Ne / peak Ne against depth:  r = {c2:+.3f}")
        print(f"        median recent Ne / peak Ne:         {median([z['recent_over_peak'] for z in g]):.3f}")

### ---- convergence ----
print(f"{len(files)} files, {len(set(s['sample'] for s in per_ind))} individuals, "
      f"-r settings {', '.join(sorted(set(s['r'] for s in per_ind)))}\n")

bad = [s for s in per_ind if s["em_requested"] is not None
       and s["em_iterations"] != s["em_requested"]]
for r in sorted(set(s["r"] for s in per_ind)):
    g = [s for s in per_ind if s["r"] == r]
    ratios = [s["theta_rho_ratio"] for s in g]
    print(f"-r {r}: {len(g)} genomes, all ran {sorted(set(s['em_iterations'] for s in g))} "
          f"of {sorted(set(s['em_requested'] for s in g))} EM iterations")
    print(f"        fitted theta/rho {min(ratios):.2f} to {max(ratios):.2f}, "
          f"median {median(ratios):.2f}")
    print(f"        N0 {min(s['N0'] for s in g):,.0f} to {max(s['N0'] for s in g):,.0f}")

if bad:
    print(f"\n{len(bad)} runs stopped short of the requested iterations:")
    for s in bad:
        print(f"  {s['sample']} r{s['r']}: {s['em_iterations']} of {s['em_requested']}")
else:
    print("\nevery run completed the requested number of EM iterations")

print("\nwhere the estimates settle, median across genomes:")
for r in sorted(by_r):
    print(f"  -r {r}")
    ks = sorted(by_r[r])
    for k in ks:
        g = by_r[r][k]
        rm = median([x["recomb"] for x in g])
        nm = median([x["Ne"] for x in g])
        if k <= 8 or k % 8 == 0 or k == ks[-1]:
            print(f"    k {k:3d}  events {rm:12,.0f}  median Ne {nm:12,.0f}")

print(f"\nWrote {OUT}/psmc_intervals.tsv, psmc_per_individual.tsv, psmc_interval_diagnostics.tsv,")
print(f"      {OUT}/psmc_genome_diagnostics.tsv, psmc_depth_correlation.tsv")
