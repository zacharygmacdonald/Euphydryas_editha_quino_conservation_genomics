#!/usr/bin/env python3
# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize and format this script.
# ============================================================
#  runs_of_homozygosity_ages.py. How far back do runs of homozygosity of a given length reach?
# WHY IT MATTERS. PSMC and SMC++ cannot resolve the last few thousand
# generations, so neither speaks to a decline in historical time. Runs of
# homozygosity can, because a run's length says when the two copies last
# shared an ancestor: recombination breaks a shared tract at a rate
# proportional to how long ago that was. This converts run length to age so
# the window each length class covers is explicit.
# THE ARITHMETIC. A tract inherited from a common ancestor g generations ago
# has an expected length of 100 / (2 g) centimorgans, so a run of L base
# pairs corresponds to g = 1 / (2 r L) generations, where r is the
# recombination rate per base pair per generation.
# THE ANSWER DEPENDS ON r, WHICH IS NOT KNOWN FOR THIS SPECIES, so a range is
# reported rather than one number. Female Lepidoptera do not recombine, so
# the sex-averaged rate is half the male rate, which pushes the ages older
# than a species recombining in both sexes would give.
# Usage: runs_of_homozygosity_ages.py [OUTDIR]
# ============================================================

import os
import sys
BASE = os.environ.get("BASE", "..")
OUT = sys.argv[1] if len(sys.argv) > 1 else f"{BASE}/outputs/checks"
### sex-averaged rates per bp per generation, and the same in cM/Mb
RATES = [float(x) for x in os.environ.get("RATES", "5e-9 1e-8 2.5e-8 5e-8").split()]
LENGTHS = [int(x) for x in os.environ.get("LENGTHS", "10000 100000 500000 1000000").split()]


def main():
    os.makedirs(OUT, exist_ok=True)
    print("age of a run, in generations, as g = 1 / (2 r L)\n")
    hdr = f"{'run length':>12s} " + " ".join(f"{r*1e8:>10.2f}" for r in RATES)
    print(f"{'':>12s} " + " ".join(f"{'cM/Mb':>10s}" for _ in RATES))
    print(hdr)
    with open(f"{OUT}/roh_dating.tsv", "w") as f:
        f.write("run_length_bp\trecombination_per_bp\tcM_per_Mb\tgenerations\n")
        for L in LENGTHS:
            cells = []
            for r in RATES:
                g = 1.0 / (2 * r * L)
                cells.append(f"{g:>10,.0f}")
                f.write(f"{L}\t{r:g}\t{r*1e8:.2f}\t{g:.0f}\n")
            print(f"{L:>12,} " + " ".join(cells))
    print("\nthe two lengths that matter here:")
    for L, what in ((100000, "the shortest class called long"),
                    (500000, "the longest run seen in any individual is below this")):
        gs = [1.0 / (2 * r * L) for r in RATES]
        print(f"  {L:,} bp, {what}: {min(gs):,.0f} to {max(gs):,.0f} generations")
    print(f"\nWrote {OUT}/roh_dating.tsv")


if __name__ == "__main__":
    main()
