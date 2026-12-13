#!/usr/bin/env python3
# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# runs_of_homozygosity_ages.py. How far back do runs of homozygosity of a
# given length reach?
#
# PSMC cannot resolve the last few thousand generations. Runs of homozygosity
# can, because a run's length reflects when the two copies last shared an
# ancestor: recombination breaks a shared tract at a rate proportional to how
# long ago that was. This converts run length to age so the window each length
# class covers is explicit, and reports the longest run observed.
#
# The arithmetic. A tract inherited from a common ancestor g generations ago
# has an expected length of 100 / (2 g) centimorgans, so a run of L base pairs
# corresponds to g = 1 / (2 r L) generations, where r is the recombination
# rate per base pair per generation.
#
# The answer depends on r, which is not known for this species, so a range is
# reported. Female Lepidoptera do not recombine, so the sex-averaged rate is
# half the male rate.
#
# The longest run is taken from the masked bcftools output in ROHDIR, with the
# same quality cutoff (MINQUAL) runs_of_homozygosity.sh applies.
#
# Usage: runs_of_homozygosity_ages.py [OUTDIR] [ROHDIR]

import glob
import os
import sys
BASE = os.environ.get("BASE", "..")
OUT = sys.argv[1] if len(sys.argv) > 1 else f"{BASE}/outputs/checks"
ROHDIR = sys.argv[2] if len(sys.argv) > 2 else f"{BASE}/outputs/roh"
MINQUAL = float(os.environ.get("MINQUAL", "30"))
### sex-averaged rates per bp per generation
RATES = [float(x) for x in os.environ.get("RATES", "5e-9 1e-8 2.5e-8 5e-8").split()]
LENGTHS = [int(x) for x in os.environ.get("LENGTHS", "10000 100000 500000 1000000").split()]


def longest_run():
    """The longest masked run of at least MINQUAL in any individual."""
    files = sorted(glob.glob(f"{ROHDIR}/*.masked.txt"))
    if not files:
        sys.exit(f"ERROR: no masked ROH output in {ROHDIR}")
    best = (0, None)
    for f in files:
        for line in open(f):
            if line.startswith("RG"):
                p = line.rstrip("\n").split("\t")
                if float(p[7]) >= MINQUAL and int(p[5]) > best[0]:
                    best = (int(p[5]), p[1])
    return best, len(files)


def main():
    os.makedirs(OUT, exist_ok=True)
    print("age of a run, in generations, as g = 1 / (2 r L)\n")
    print(f"{'':>12s} " + " ".join(f"{'cM/Mb':>10s}" for _ in RATES))
    print(f"{'run length':>12s} " + " ".join(f"{r*1e8:>10.2f}" for r in RATES))
    with open(f"{OUT}/roh_dating.tsv", "w") as f:
        f.write("run_length_bp\trecombination_per_bp\tcM_per_Mb\tgenerations\n")
        for L in LENGTHS:
            cells = []
            for r in RATES:
                g = 1.0 / (2 * r * L)
                cells.append(f"{g:>10,.0f}")
                f.write(f"{L}\t{r:g}\t{r*1e8:.2f}\t{g:.0f}\n")
            print(f"{L:>12,} " + " ".join(cells))
    (L, who), n = longest_run()
    gs = [1.0 / (2 * r * L) for r in RATES] if L else [float("nan")]
    print(f"\nlongest run of quality >= {MINQUAL:g} across {n} individuals: {L:,} bp ({who}), "
          f"{min(gs):,.0f} to {max(gs):,.0f} generations")
    print("100,000 bp, the shortest class called long: "
          f"{min(1.0 / (2 * r * 1e5) for r in RATES):,.0f} to {max(1.0 / (2 * r * 1e5) for r in RATES):,.0f} generations")
    with open(f"{OUT}/roh_longest_run.tsv", "w") as f:
        f.write("min_quality\tindividuals\tlongest_run_bp\tsample\n")
        f.write(f"{MINQUAL:g}\t{n}\t{L}\t{who}\n")
    print(f"\nWrote {OUT}/roh_dating.tsv and {OUT}/roh_longest_run.tsv")


if __name__ == "__main__":
    main()
