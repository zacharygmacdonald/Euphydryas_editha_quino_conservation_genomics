#!/usr/bin/env python3
# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# fst_windows_and_chromosome_divergence.py. The highest-F_ST 10 kb windows in
# each contrast, the overlap between the two contrasts, and whether
# per-chromosome dXY scales with chromosome length.
#
# Inputs:  $OUT_DIR/figure_tables/
#          pixy_{county,riverside_elev}_${WINDOW}_{fst,dxy,pi}.csv (WINDOW,
#          default 10kb) and $OUT_DIR/figure_tables/scaffold_key.csv (both
#          written by figure_data_tables.R)
# Outputs: $OUT_DIR/supplementary/fst_top_windows.tsv,
#          $OUT_DIR/supplementary/dxy_by_chromosome.tsv,
#          $OUT_DIR/supplementary/dxy_length_correlation.tsv, and
#          $OUT_DIR/supplementary/fst_top_window_overlap.tsv
# Usage:   python3 fst_windows_and_chromosome_divergence.py
"""
The no_snps column. pixy_diversity_divergence.sh requires pixy 2.2.4 or newer,
the first version that counts the no_snps column of the F_ST output
correctly, so no_snps is used here.

SNP counts are reported next to every window. Weir and Cockerham F_ST in a
single 10 kb window is estimated from however many variable sites fall in it.
With few sites the estimator has high variance and its extreme values are
noise, so a ranking by F_ST with no regard to the SNP count tends to return
the windows with the least data rather than the most differentiated regions.
The top twenty are therefore reported with their SNP counts beside them, the
genome-wide distribution of SNP counts is reported alongside, and the same
ranking is repeated over windows carrying at least the median number of SNPs.

Per-chromosome dXY is computed from sums, as in
pixy_genomewide_summaries.py: sum count_diffs and
sum count_comparisons across a chromosome's windows and divide. Averaging
per-window dXY values weights a window with ten comparable sites the same as
one with ten thousand. The mean of per-window dXY values is also reported.

Reads the windowed pixy tables and writes its own files. Nothing is
recomputed from the variant calls.
"""
import sys, os, csv
from statistics import median, mean

REPO = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.environ.get("OUT_DIR", os.path.join(REPO, "results"))
PD  = os.path.join(OUT_DIR, "figure_tables")
OUT = os.path.join(OUT_DIR, "supplementary")

### Settings. The contrasts to rank, how many windows to report, and the window
### width whose tables are read; these are the names pixy wrote.
TOPN = 20
WINDOW = os.environ.get("WINDOW", "10kb")
CONTRASTS = {"county": "Riverside vs San Diego",
             "riverside_elev": "Riverside High vs Riverside Low"}
STATS = ("fst", "dxy", "pi")

### Inputs are checked before anything is written, so a missing table stops the
### run rather than leaving a partial set of outputs.
missing = [f"{PD}/pixy_{c}_{WINDOW}_{s}.csv" for c in CONTRASTS for s in STATS
           if not os.path.exists(f"{PD}/pixy_{c}_{WINDOW}_{s}.csv")]
if not os.path.exists(f"{PD}/scaffold_key.csv"):
    missing.append(f"{PD}/scaffold_key.csv")
if missing:
    sys.exit("missing input:\n  " + "\n  ".join(missing))
os.makedirs(OUT, exist_ok=True)

def num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None

### chromosome labels and lengths
key = {}
for r in csv.DictReader(open(f"{PD}/scaffold_key.csv")):
    key[r["accession"]] = (r["chr_label"], int(r["length_bp"]), r["analyzed"] == "TRUE")

def load(contrast, stat):
    p = f"{PD}/pixy_{contrast}_{WINDOW}_{stat}.csv"
    if not os.path.exists(p):
        sys.exit(f"ERROR: missing {p}")
    return list(csv.DictReader(open(p)))

top_rows, chrom_rows = [], []
tops, tops_f = {}, {}

for c, label in CONTRASTS.items():
    fst = load(c, "fst")
    dxy = load(c, "dxy")
    pi = load(c, "pi")

    wkey = lambda r: (r["chromosome"], int(r["window_pos_1"]), int(r["window_pos_2"]))
    dmap = {wkey(r): r for r in dxy}
    pmap = {}
    for r in pi:
        pmap.setdefault(wkey(r), {})[r["pop"]] = r
    groups = sorted({r["pop"] for r in pi})

    usable = [r for r in fst if num(r["avg_wc_fst"]) is not None]
    snps = [int(r["no_snps"]) for r in usable]
    med = median(snps)
    print(f"\n{label}:")
    print(f"  windows with an F_ST value: {len(usable):,} of {len(fst):,}")
    print(f"  SNPs per window: median {med:.0f}, mean {mean(snps):.1f}, "
          f"range {min(snps)} to {max(snps)}")

    def rank(rows, tag):
        out = []
        for i, r in enumerate(sorted(rows, key=lambda x: -num(x["avg_wc_fst"]))[:TOPN], 1):
            k = wkey(r)
            d = dmap.get(k, {})
            lab, length, _ = key.get(r["chromosome"], ("", 0, False))
            row = dict(contrast=c, contrast_label=label, ranking=tag, rank=i,
                       chromosome=r["chromosome"], chr_label=lab,
                       window_pos_1=k[1], window_pos_2=k[2],
                       avg_wc_fst=num(r["avg_wc_fst"]), no_snps=int(r["no_snps"]),
                       wc_fst_a=num(r["wc_fst_a"]), wc_fst_b=num(r["wc_fst_b"]),
                       wc_fst_c=num(r["wc_fst_c"]),
                       avg_dxy=num(d.get("avg_dxy")) if d else None,
                       dxy_no_sites=int(d["no_sites"]) if d else None)
            for g in groups:
                pr = pmap.get(k, {}).get(g)
                row[f"pi_{g}"] = num(pr["avg_pi"]) if pr else None
                row[f"pi_no_sites_{g}"] = int(pr["no_sites"]) if pr else None
            out.append(row)
        return out

    all_top = rank(usable, "all windows")
    filt = [r for r in usable if int(r["no_snps"]) >= med]
    med_top = rank(filt, f"no_snps >= median ({med:.0f})")
    top_rows += all_top + med_top
    tops[c] = {(r["chromosome"], r["window_pos_1"]) for r in all_top}
    tops_f[c] = {(r["chromosome"], r["window_pos_1"]) for r in med_top}

    ts = [r["no_snps"] for r in all_top]
    print(f"  top {TOPN} by F_ST, unfiltered: F_ST {all_top[0]['avg_wc_fst']:.4f} to "
          f"{all_top[-1]['avg_wc_fst']:.4f}, SNPs per window {min(ts)} to {max(ts)} "
          f"(median {median(ts):.0f})")
    if median(ts) < med:
        print(f"  NOTE: the top windows carry fewer SNPs than the genome-wide median "
              f"({median(ts):.0f} against {med:.0f}); this ranking is selecting thin windows")
    ts2 = [r["no_snps"] for r in med_top]
    print(f"  top {TOPN} among windows at or above the median SNP count: F_ST "
          f"{med_top[0]['avg_wc_fst']:.4f} to {med_top[-1]['avg_wc_fst']:.4f}, "
          f"SNPs {min(ts2)} to {max(ts2)}")

    ### per-chromosome dXY against chromosome length
    agg = {}
    for r in dxy:
        ch = r["chromosome"]
        if ch not in key or not key[ch][2]:
            continue
        a = agg.setdefault(ch, [0.0, 0.0, []])
        cd, cc = num(r["count_diffs"]), num(r["count_comparisons"])
        if cd is not None and cc:
            a[0] += cd; a[1] += cc
        v = num(r["avg_dxy"])
        if v is not None:
            a[2].append(v)
    for ch, (cd, cc, vals) in sorted(agg.items(), key=lambda kv: -key[kv[0]][1]):
        chrom_rows.append(dict(contrast=c, contrast_label=label,
                               chromosome=ch, chr_label=key[ch][0],
                               length_bp=key[ch][1],
                               dxy_summed=cd / cc if cc else None,
                               dxy_window_mean=mean(vals) if vals else None,
                               windows=len(vals)))

### top-twenty overlap
ks = list(CONTRASTS)
shared = tops[ks[0]] & tops[ks[1]]
shared_f = tops_f[ks[0]] & tops_f[ks[1]]
print(f"\noverlap of the top {TOPN} between contrasts:")
print(f"  unfiltered: {len(shared)} of {TOPN} windows appear in both")
for ch, p1 in sorted(shared):
    print(f"    {key.get(ch, ('',0,False))[0] or ch}:{p1}")
print(f"  at or above the median SNP count: {len(shared_f)} of {TOPN}")
for ch, p1 in sorted(shared_f):
    print(f"    {key.get(ch, ('',0,False))[0] or ch}:{p1}")

### correlation of per-chromosome dXY with length
print(f"\nper-chromosome dXY against chromosome length:")
def pearson(x, y):
    n = len(x); mx, my = mean(x), mean(y)
    sxy = sum((a-mx)*(b-my) for a, b in zip(x, y))
    sxx = sum((a-mx)**2 for a in x); syy = sum((b-my)**2 for b in y)
    return sxy/(sxx*syy)**0.5 if sxx and syy else float("nan")
def ranks(v):
    o = sorted(range(len(v)), key=lambda i: v[i]); r = [0.0]*len(v); i = 0
    while i < len(o):
        j = i
        while j+1 < len(o) and v[o[j+1]] == v[o[i]]: j += 1
        for t in range(i, j+1): r[o[t]] = (i+j)/2+1
        i = j+1
    return r
corr_rows = []
for c, label in CONTRASTS.items():
    g = [r for r in chrom_rows if r["contrast"] == c and r["dxy_summed"] is not None]
    L = [r["length_bp"] for r in g]
    for field in ("dxy_summed", "dxy_window_mean"):
        v = [r[field] for r in g]
        pr = pearson(L, v); sp = pearson(ranks(L), ranks(v))
        corr_rows.append(dict(contrast=c, contrast_label=label, measure=field,
                              chromosomes=len(g), pearson_r=pr, spearman_rho=sp))
        print(f"  {label:34s} {field:16s} n={len(g)}  Pearson {pr:+.4f}  Spearman {sp:+.4f}")

def write(path, rows):
    """Column union, not the first row's keys: the two contrasts have different
    population names, so their pi columns differ and a header taken from one
    contrast has no place to put the other's values."""
    if not rows:
        return
    cols = []
    for r in rows:
        for k in r:
            if k not in cols:
                cols.append(k)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if r.get(k) is None else r.get(k, "")) for k in cols})

write(f"{OUT}/fst_top_windows.tsv", top_rows)
write(f"{OUT}/dxy_by_chromosome.tsv", chrom_rows)
write(f"{OUT}/dxy_length_correlation.tsv", corr_rows)
with open(f"{OUT}/fst_top_window_overlap.tsv", "w") as fh:
    fh.write("quantity\tvalue\n")
    fh.write(f"top_n\t{TOPN}\n")
    fh.write(f"shared_windows_unfiltered\t{len(shared)}\n")
    fh.write(f"shared_list_unfiltered\t{';'.join(f'{key.get(c,(c,))[0] or c}:{p}' for c, p in sorted(shared))}\n")
    fh.write(f"shared_windows_min_snps_median\t{len(shared_f)}\n")
    fh.write(f"shared_list_min_snps_median\t{';'.join(f'{key.get(c,(c,))[0] or c}:{p}' for c, p in sorted(shared_f))}\n")
for f in ("fst_top_windows.tsv", "dxy_by_chromosome.tsv",
          "dxy_length_correlation.tsv", "fst_top_window_overlap.tsv"):
    if not os.path.getsize(f"{OUT}/{f}"):
        sys.exit(f"{f} was written empty")

print(f"\nWrote {OUT}/fst_top_windows.tsv, dxy_by_chromosome.tsv, "
      f"dxy_length_correlation.tsv, and fst_top_window_overlap.tsv")
