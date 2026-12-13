#!/usr/bin/env python3
# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# psmc_trajectories_and_diagnostics.py. Parses the PSMC output files into
# tables of trajectories, fitted parameters, and the diagnostics used to decide
# which intervals are plotted.
#
# Inputs:  $OUT_DIR/psmc/<sample>.r<r>.psmc (psmc_demographic_history.sh),
#          $OUT_DIR/figure_data/individual_summary.tsv (individual_summary_table.py;
#          optional, holds mean_depth, het, callable_fraction, and elev_m per
#          sample), and <repo>/inputs/scaling_decisions.tsv (mutation rate and
#          psmcfa bin size)
# Outputs: under $OUT_DIR/supplementary/: psmc_intervals.tsv,
#          psmc_individual_summary.tsv, psmc_interval_diagnostics.tsv,
#          psmc_kept_intervals.tsv, psmc_genome_diagnostics.tsv,
#          psmc_depth_correlation.tsv, and psmc_spread.tsv
# Usage:   python3 psmc_trajectories_and_diagnostics.py
"""
Why parsing is a separate script. PSMC writes an iteration log. Turning it into
a trajectory means choosing the final EM block, reading the scaling out of it,
and knowing which RS field is which, so it is done once here and every other
script reads the tables.

Recombination events per interval. PSMC's estimate in an interval is only as
good as the number of recombination events that fall in it. The recent and the
most ancient intervals hold few, and their size estimates are unstable as a
result, so intervals are kept only where every genome has at least
MIN_EVENTS events behind them. The count is read directly from the RS line,
whose fields are

    RS  k  t_k  lambda_k  n_recomb * a0[k]  sigma_k  post_sigma_k

(aux.c in the PSMC source). The fourth numeric field is already the expected
number of recombination events in interval k: the per-interval values sum to
the n_recomb total on the MM line of the same block, and the script checks that
they do. sigma_k and post_sigma_k are proportions that each sum to 1.

Kept intervals. PSMC was run with a parameter pattern (-p) that ties
consecutive intervals to one shared size estimate. An interval is kept only if
every interval in its parameter block clears MIN_EVENTS in every genome at that
-r, so a block is never split. The kept range is the longest run of
consecutive kept blocks.

The fitted theta/rho. The -r given to PSMC is a starting value for theta/rho.
The fitted ratio comes from the TR line of the final block and is written here
per individual per -r.

Outputs, in $OUT_DIR/supplementary:
  psmc_intervals.tsv            one row per individual, -r, and interval
  psmc_individual_summary.tsv   fitted parameters per individual and -r
  psmc_interval_diagnostics.tsv events and Ne across genomes, per -r and k
  psmc_kept_intervals.tsv       the kept range per -r
  psmc_genome_diagnostics.tsv   recent and peak Ne per genome, per -r
  psmc_depth_correlation.tsv    recent Ne against sequencing depth, per -r
  psmc_spread.tsv               between-genome spread and its correlates, per -r
"""
import sys, os, re, glob, csv, math
from statistics import median, mean, stdev

REPO = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.environ.get("OUT_DIR", os.path.join(REPO, "results"))
PSMC_OUT = os.path.join(OUT_DIR, "psmc")
OUT = os.path.join(OUT_DIR, "supplementary")
PER_IND = os.path.join(OUT_DIR, "figure_data", "individual_summary.tsv")

MU = 2.9e-9          # per base per generation; default, replaced by the main value in inputs/scaling_decisions.tsv
BIN = 100            # psmcfa bin size; default, replaced likewise
MIN_EVENTS = float(os.environ.get("MIN_EVENTS", "4000"))   # events every genome needs in a kept interval

dec = os.path.join(REPO, "inputs", "scaling_decisions.tsv")
if os.path.exists(dec):
    with open(dec) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["parameter"] == "mutation_rate_per_base_per_generation" and r["role"] == "main":
                MU = float(r["value"])
            if r["parameter"] == "psmcfa_bin_bp" and r["role"] == "main":
                BIN = int(float(r["value"]))


def blocks_from_pattern(pat):
    """Parameter blocks, as lists of interval indices, from a pattern like 4+25*2+4+6."""
    sizes = []
    for term in pat.split("+"):
        if "*" in term:
            n, s = term.split("*")
            sizes += [int(s)] * int(n)
        else:
            sizes.append(int(term))
    out, k = [], 0
    for s in sizes:
        out.append(list(range(k, k + s)))
        k += s
    return out


def parse(path):
    """Return (per-interval rows, per-individual summary, pattern) for one .psmc file."""
    ln = open(path, errors="replace").read().split("\n")
    ends = [i for i, x in enumerate(ln) if x.startswith("//")]
    if not ends:
        raise ValueError(f"no iteration blocks in {path}")

    ### The header records what was asked for; the blocks record what was done.
    want, pattern = None, None
    for x in ln[:ends[0]]:
        m = re.search(r"n_iterations:\s*(\d+)", x)
        if m:
            want = int(m.group(1))
        m = re.search(r"pattern:([0-9+*]+)", x)
        if m:
            pattern = m.group(1)

    ### Each block is terminated by //, so the converged fit is the text before
    ### the last marker.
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
    did = int(rd.split("\t")[1]) if rd else None
    loglik = float(lk.split("\t")[1]) if lk else None
    N0 = theta / (4 * MU) / BIN

    rows = []
    for f in rs:
        ### RS: k, t_k, lambda_k, n_recomb * a0[k], sigma_k, post_sigma_k
        k = int(f[1]); t = float(f[2]); lam = float(f[3]); ev = float(f[4])
        rows.append(dict(k=k, t_scaled=t, lambda_=lam, recomb=ev,
                         generations=2 * N0 * t, Ne=N0 * lam))

    ### The per-interval counts must add up to the block's total. A mismatch
    ### means the RS fields are not laid out as above, and every threshold
    ### applied to the counts would be wrong.
    total = sum(r["recomb"] for r in rows)
    if mm:
        m = re.search(r"n_recomb:\s*([0-9.eE+-]+)", mm)
        if m and abs(total - float(m.group(1))) > 1e-3 * max(1.0, float(m.group(1))):
            raise ValueError(f"RS event counts sum to {total:.3f}, MM n_recomb is "
                             f"{m.group(1)}, in {path}")

    summary = dict(theta=theta, rho=rho,
                   theta_rho_ratio=(theta / rho if rho else float("nan")),
                   total_events=total, N0=N0,
                   em_iterations=did, em_requested=want, loglik=loglik,
                   intervals=len(rows), blocks=len(ends))
    return rows, summary, pattern


files = sorted(glob.glob(os.path.join(PSMC_OUT, "*.r*.psmc")))
if not files:
    sys.exit(f"ERROR: no .psmc files under {PSMC_OUT}")

intervals, per_ind, patterns = [], [], set()
for f in files:
    b = os.path.basename(f)
    samp = re.sub(r"\.r[0-9.]+\.psmc$", "", b)
    r = re.sub(r"^.*\.r([0-9.]+)\.psmc$", r"\1", b)
    try:
        rows, s, pat = parse(f)
    except ValueError as e:
        sys.exit(f"ERROR: {e}")
    patterns.add(pat)
    for row in rows:
        row.update(sample=samp, r=r)
        intervals.append(row)
    s.update(sample=samp, r=r)
    per_ind.append(s)

if len(patterns) != 1 or None in patterns:
    sys.exit(f"ERROR: the runs do not share one parameter pattern: {sorted(map(str, patterns))}")
PATTERN = patterns.pop()
BLOCKS = blocks_from_pattern(PATTERN)

os.makedirs(OUT, exist_ok=True)


def write_tsv(path, cols, rows, fmt="{:.10g}"):
    with open(path + ".tmp", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n",
                           extrasaction="ignore")
        w.writeheader()
        for row in rows:
            w.writerow({c: (fmt.format(row[c]) if isinstance(row[c], float) else row[c])
                        for c in cols})
    os.replace(path + ".tmp", path)


write_tsv(f"{OUT}/psmc_intervals.tsv",
          ["sample", "r", "k", "t_scaled", "lambda_", "recomb", "generations", "Ne"], intervals)
write_tsv(f"{OUT}/psmc_individual_summary.tsv",
          ["sample", "r", "theta", "rho", "theta_rho_ratio", "total_events", "N0",
           "em_iterations", "em_requested", "loglik", "intervals", "blocks"],
          sorted(per_ind, key=lambda z: (z["r"], z["sample"])))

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

### The kept range
KEPT = {}
krows = []
for r in sorted(by_r):
    minev = {k: min(x["recomb"] for x in by_r[r][k]) for k in by_r[r]}
    ok = [all(minev.get(k, 0) >= MIN_EVENTS for k in b) for b in BLOCKS]
    best, cur = [], []
    for b, good in zip(BLOCKS, ok):
        if good:
            cur = cur + [b]
            if sum(map(len, cur)) > sum(map(len, best)):
                best = cur
        else:
            cur = []
    if not best:
        sys.exit(f"ERROR: no parameter block clears {MIN_EVENTS:g} events in every genome at -r {r}")
    lo, hi = best[0][0], best[-1][-1]
    KEPT[r] = (lo, hi, len(best[0]))
    before = max((k for k in minev if k < lo), default=None)
    gm = lambda k: median(x["generations"] for x in by_r[r][k])
    krows.append(dict(r=r, min_events=MIN_EVENTS, pattern=PATTERN, k_first=lo, k_last=hi,
                      first_block_size=len(best[0]),
                      min_events_in_range=min(minev[k] for k in range(lo, hi + 1)),
                      min_events_first_block=min(minev[k] for k in best[0]),
                      k_before=before if before is not None else "NA",
                      min_events_k_before=minev[before] if before is not None else float("nan"),
                      generations_first=gm(lo), generations_last=gm(hi)))
write_tsv(f"{OUT}/psmc_kept_intervals.tsv",
          ["r", "min_events", "pattern", "k_first", "k_last", "first_block_size",
           "min_events_in_range", "min_events_first_block", "k_before",
           "min_events_k_before", "generations_first", "generations_last"], krows, "{:.6g}")

### Per-genome covariates
cov = {}
if os.path.exists(PER_IND):
    with open(PER_IND) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            c = {}
            for nm in ("mean_depth", "het", "callable_fraction", "elev_m"):
                if row.get(nm) not in (None, "", "NA"):
                    c[nm] = float(row[nm])
            cov[row["sample"]] = c
else:
    print(f"note: {PER_IND} not found, so the depth and spread correlations are not computed")


def pearson(x, y):
    n = len(x)
    if n < 3:
        return float("nan")
    mx, my = sum(x) / n, sum(y) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    sxx = sum((a - mx) ** 2 for a in x)
    syy = sum((b - my) ** 2 for b in y)
    return sxy / (sxx * syy) ** 0.5 if sxx > 0 and syy > 0 else float("nan")


def partial(x, y, z):
    rxy, rxz, ryz = pearson(x, y), pearson(x, z), pearson(y, z)
    d = math.sqrt((1 - rxz ** 2) * (1 - ryz ** 2))
    return rxy if d == 0 else (rxy - rxz * ryz) / d


def cv(v):
    m = mean(v)
    return stdev(v) / m if len(v) > 1 and m else float("nan")


### Recent and peak Ne per genome, within the kept range
### Recent Ne is the first kept interval. The peak is the largest Ne inside the
### kept range, so both ends of the ratio rest on intervals that clear the
### same event threshold.
gd = []
for s in per_ind:
    lo, hi, _ = KEPT[s["r"]]
    g = sorted([x for x in intervals if x["sample"] == s["sample"] and x["r"] == s["r"]
                and lo <= x["k"] <= hi], key=lambda z: z["k"])
    pk = max(g, key=lambda z: z["Ne"]); rec = g[0]
    gd.append(dict(sample=s["sample"], r=s["r"],
                   mean_depth=cov.get(s["sample"], {}).get("mean_depth", float("nan")),
                   k_recent=rec["k"], recent_Ne=rec["Ne"], recent_generations=rec["generations"],
                   k_peak=pk["k"], peak_Ne=pk["Ne"], peak_generations=pk["generations"],
                   recent_over_peak=rec["Ne"] / pk["Ne"]))
write_tsv(f"{OUT}/psmc_genome_diagnostics.tsv",
          ["sample", "r", "mean_depth", "k_recent", "recent_Ne", "recent_generations",
           "k_peak", "peak_Ne", "peak_generations", "recent_over_peak"],
          sorted(gd, key=lambda z: (z["r"], z["sample"])), "{:.6g}")

### Median trajectory across genomes, so recent and peak Ne are read at matched
### intervals rather than at each genome's own extremes.
medtraj = {}
for r in sorted(by_r):
    lo, hi, _ = KEPT[r]
    med = {k: median(x["Ne"] for x in by_r[r][k]) for k in range(lo, hi + 1)}
    kp = max(med, key=med.get)
    medtraj[r] = dict(k_peak=kp, peak=med[kp], recent=med[lo],
                   gen_peak=median(x["generations"] for x in by_r[r][kp]),
                   gen_recent=median(x["generations"] for x in by_r[r][lo]))

with open(f"{OUT}/psmc_depth_correlation.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["r", "genomes", "r_recent_Ne_vs_depth", "r_recent_over_peak_vs_depth",
                "depth_min", "depth_max", "recent_over_peak_median",
                "median_trajectory_k_peak", "median_trajectory_peak_Ne",
                "median_trajectory_recent_Ne", "median_trajectory_recent_over_peak"])
    for r in sorted(by_r):
        g = [z for z in gd if z["r"] == r and z["mean_depth"] == z["mean_depth"]]
        d = [z["mean_depth"] for z in g]
        c1 = pearson([z["recent_Ne"] for z in g], d) if len(g) >= 3 else float("nan")
        c2 = pearson([z["recent_over_peak"] for z in g], d) if len(g) >= 3 else float("nan")
        D = medtraj[r]
        w.writerow([r, len(g), f"{c1:+.4f}", f"{c2:+.4f}",
                    f"{min(d):.1f}" if d else "NA", f"{max(d):.1f}" if d else "NA",
                    f"{median(z['recent_over_peak'] for z in gd if z['r'] == r):.4f}",
                    D["k_peak"], f"{D['peak']:.0f}", f"{D['recent']:.0f}",
                    f"{D['recent'] / D['peak']:.4f}"])

### Between-genome spread and what it tracks
### Spread is the coefficient of variation of Ne across genomes in each
### interval. The first kept block is compared with the rest of the kept
### range, and a genome's recent and mean size are correlated with its own
### heterozygosity, depth, callable fraction, and elevation. PSMC sets its size
### scale from the genome's own theta, so a strong heterozygosity correlation
### is expected by construction.
srows = []
for r in sorted(by_r):
    lo, hi, fb = KEPT[r]
    cvk = {k: cv([x["Ne"] for x in by_r[r][k]]) for k in range(lo, hi + 1)}
    first = [cvk[k] for k in range(lo, lo + fb)]
    rest = [cvk[k] for k in range(lo + fb, hi + 1)]
    srows.append(dict(r=r, measure="cv_Ne_first_kept_block", value=median(first),
                      n=len(first), note=f"k {lo} to {lo + fb - 1}"))
    srows.append(dict(r=r, measure="cv_Ne_rest_of_kept_range_median", value=median(rest),
                      n=len(rest), note=f"k {lo + fb} to {hi}"))
    srows.append(dict(r=r, measure="cv_ratio_first_block_over_rest",
                      value=median(first) / median(rest), n=len(rest), note=""))
    gs = sorted(s["sample"] for s in per_ind
                if s["r"] == r and all(nm in cov.get(s["sample"], {}) for nm in
                                       ("mean_depth", "het", "callable_fraction", "elev_m")))
    if len(gs) >= 3:
        rec = {x["sample"]: x["Ne"] for x in by_r[r][lo]}
        mret = {g: mean(x["Ne"] for k in range(lo, hi + 1) for x in by_r[r][k] if x["sample"] == g)
                for g in gs}
        het = [cov[g]["het"] for g in gs]; dep = [cov[g]["mean_depth"] for g in gs]
        cal = [cov[g]["callable_fraction"] for g in gs]; elv = [cov[g]["elev_m"] for g in gs]
        rr = [rec[g] for g in gs]; mm = [mret[g] for g in gs]
        for meas, val in (("r_recent_Ne_vs_het", pearson(het, rr)),
                          ("r_recent_Ne_vs_depth", pearson(dep, rr)),
                          ("r_recent_Ne_vs_elevation", pearson(elv, rr)),
                          ("r_het_vs_depth", pearson(dep, het)),
                          ("r_mean_kept_Ne_vs_callable_given_het", partial(cal, mm, het)),
                          ("r_mean_kept_Ne_vs_depth_given_het", partial(dep, mm, het))):
            srows.append(dict(r=r, measure=meas, value=val, n=len(gs), note=""))
write_tsv(f"{OUT}/psmc_spread.tsv", ["r", "measure", "value", "n", "note"], srows, "{:.6g}")

### Report
print(f"{len(files)} files, {len(set(s['sample'] for s in per_ind))} individuals, "
      f"-r settings {', '.join(sorted(set(s['r'] for s in per_ind)))}, pattern {PATTERN}\n")
for r in sorted(set(s["r"] for s in per_ind)):
    g = [s for s in per_ind if s["r"] == r]
    ratios = [s["theta_rho_ratio"] for s in g]
    print(f"-r {r}: {len(g)} genomes, all ran {sorted(set(s['em_iterations'] for s in g))} "
          f"of {sorted(set(s['em_requested'] for s in g))} EM iterations")
    print(f"        fitted theta/rho {min(ratios):.2f} to {max(ratios):.2f}, median {median(ratios):.2f}")
    print(f"        N0 {min(s['N0'] for s in g):,.0f} to {max(s['N0'] for s in g):,.0f}")
bad = [s for s in per_ind if s["em_requested"] is not None and s["em_iterations"] != s["em_requested"]]
print(f"\n{len(bad)} runs stopped short of the requested iterations" if bad else
      "\nevery run completed the requested number of EM iterations")

print(f"\nkept intervals, at least {MIN_EVENTS:,.0f} events in every genome, whole parameter blocks:")
for k in krows:
    print(f"  -r {k['r']}: k {k['k_first']} to {k['k_last']}, about {k['generations_first']:,.0f} to "
          f"{k['generations_last']:,.0f} generations; fewest events in the range "
          f"{k['min_events_in_range']:,.0f}, in the first kept block {k['min_events_first_block']:,.0f}; "
          f"at k {k['k_before']} the fewest is {k['min_events_k_before']:,.0f}")
print("\nmedian trajectory within the kept range:")
for r in sorted(medtraj):
    D = medtraj[r]
    print(f"  -r {r}: peak {D['peak']:,.0f} at k {D['k_peak']} (~{D['gen_peak']:,.0f} generations); "
          f"first kept interval {D['recent']:,.0f} (~{D['gen_recent']:,.0f} generations), "
          f"{100 * D['recent'] / D['peak']:.0f}% of the peak")
print("\nspread and its correlates:")
for s in srows:
    print(f"  -r {s['r']}  {s['measure']:40s} {s['value']:+.3f}  n={s['n']}  {s['note']}")
print(f"\nWrote {OUT}/psmc_intervals.tsv, psmc_individual_summary.tsv, psmc_interval_diagnostics.tsv,")
print(f"      psmc_kept_intervals.tsv, psmc_genome_diagnostics.tsv, psmc_depth_correlation.tsv, psmc_spread.tsv")
