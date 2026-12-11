#!/usr/bin/env python3
# Author: Zachary G. MacDonald (zmacdona@ucr.edu)
# Claude (Anthropic) was used to standardize and format this script.
# ============================================================
#  variant_sharing_between_groups.py. Sharing of polymorphic sites between groups, for a Venn-style
# figure.
# WHAT IS COUNTED. A SITE, not an allele. A site is polymorphic in a group
# when both alleles are present among that group's called genotypes: at least
# one individual carries the reference and at least one carries the
# alternate. Shared sites are polymorphic in both groups, and private sites
# are polymorphic in one and not the other.
# ONE FIXED SET OF SITES FOR EVERYTHING. The sites are those where all 59
# individuals have a genotype, chosen once, before any group is formed and
# before any subsampling. Every count in the table is over that same set, and
# its size is written into the table so the denominator is on the record.
# WHY IT HAS TO BE FIXED. 10 uses a different rule: the sites called in
# everybody being compared at that moment. That is right for one comparison
# and wrong for a figure showing two side by side, because the two
# comparisons then rest on different numbers of sites, and circles drawn to
# scale invite a reader to compare them. Worse, the rule makes counts rise
# when individuals are REMOVED, since dropping an individual removes a chance
# for a genotype to be missing and lets more sites in. With the set fixed in
# advance, subsampling can only lower a count, which is what a reader
# expects.
# A site fixed for the alternate allele in a group is NOT polymorphic there,
# so it is not counted, even though the group carries an allele the other may
# lack. That is the difference between counting sites and counting alleles,
# and it is the reason the two give different pictures.
# SHARING ITSELF DEPENDS ON SAMPLE SIZE, which is the trap this script is
# built around. A site counts as shared only when BOTH groups show both
# alleles, and a group of 29 shows both alleles far more often than a group of
# 13. So a comparison of two large groups will always look more shared than a
# comparison of two small ones, whatever the biology. Two comparisons drawn
# side by side with areas to scale cannot be read against each other unless
# every group is the same size.
# LOCALITY STRUCTURE IS A SECOND TRAP. Individuals from one locality are more
# alike than individuals from different ones, and the groups are not spread
# alike: Riverside High holds 13 individuals from 5 localities, San Diego 29
# from psmc_select_individuals.sh. Matching the number of individuals does not match the number of
# independent places they came from.
# FIVE SCHEMES ARE THEREFORE REPORTED, and which one to plot depends on the
# claim being made:
#   all               every individual, for reference
#   equal_n           both groups of a comparison cut to the smaller
#   n13               every group cut to 13, the largest size all four groups
#                     can supply, so the two comparisons are commensurable
#   one_per_locality  one individual per locality, every locality the group
#                     has, which removes within-locality clustering but leaves
#                     the groups unequal in size
#   equal_localities  the same number of localities in both groups, one
#                     individual from each, so size and spread both match
# THE SPREAD MATTERS AS MUCH AS THE MEAN. Every scheme is drawn 100 times and
# the 5th and 95th percentiles are reported beside the mean, along with the
# proportion of draws in which the first group holds more private sites than
# the second. A difference that holds in 55 draws of 100 is not a finding.
# WHY THE SUBSAMPLED COUNTS ARE THE ONES TO PLOT. All three counts depend on
# how many individuals were sampled, and not gently. A larger group finds more
# alleles simply by looking harder, so it appears to hold more private alleles
# and to contain more of the smaller group's variation. In this dataset the
# effect is large enough to reverse the direction of the answer: comparing 13
# high-elevation individuals with 46 low-elevation ones, low appears to hold
# thirteen times more private alleles, while at 13 against 13 the two are
# close and the sign flips. A Venn diagram drawn from unequal samples would
# be a picture of the sampling.
# Both versions are written, marked by the subsampled column, so the
# unsubsampled counts remain available and the difference is visible.
# THE GENOTYPES COME FROM THE PLINK VARIANT SET rather than the VCF that 10
# reads. Every locus there is a single-base biallelic SNP, checked in the
# audit, so the two encodings carry the same alleles, and the script confirms
# it by reproducing 10's published elevation counts exactly before doing
# anything else.
# Usage: variant_sharing_between_groups.py [OUTFILE]
# ============================================================

import csv
import os
import random
import sys

import numpy as np
BASE = os.environ.get("BASE", "..")
PLINK = os.environ.get("PLINK", f"{BASE}/outputs/variants/quino")
POPDIR = os.environ.get("POPDIR", f"{BASE}/outputs/pops")
KEEP = os.environ.get("KEEP", f"{BASE}/outputs/quino_keep.txt")
OUT = sys.argv[1] if len(sys.argv) > 1 else f"{BASE}/outputs/figure_data/variant_sharing.csv"
NDRAW = int(os.environ.get("NDRAW", os.environ.get("NSUB", "100")))
N13 = int(os.environ.get("N13", "13"))
META = os.environ.get("META", f"{BASE}/Euphydryas_metadata_vcf_order.csv")
DIROUT = os.environ.get("DIROUT", f"{BASE}/outputs/figure_data/variant_sharing_direction.csv")
LOCOUT = os.environ.get("LOCOUT", f"{BASE}/outputs/figure_data/group_localities.csv")
SEED = int(os.environ.get("SEED", "20260922"))
SELFCHECK = os.environ.get("SELFCHECK", "1") == "1"


def load_bitmasks(prefix):
    """One bit per individual: who carries the alternate allele, who carries
    the reference, and who has no genotype. Sixty-four individuals at most,
    because membership is held in a 64-bit word, as in 10."""
    fam = [l.split()[1] for l in open(prefix + ".fam")]
    n = len(fam)
    if n == 0 or n > 64:
        sys.exit(f"ERROR: {n} individuals; membership is held in a 64-bit word")
    L = sum(1 for _ in open(prefix + ".bim"))
    bpl = (n + 3) // 4
    dos = np.array([2, -1, 1, 0], dtype=np.int8)      # hom A1, missing, het, hom A2
    w = (np.uint64(1) << np.arange(n, dtype=np.uint64))
    alt = np.empty(L, dtype=np.uint64); ref = np.empty(L, dtype=np.uint64)
    miss = np.empty(L, dtype=np.uint64)
    done = 0; CH = 200000
    with open(prefix + ".bed", "rb") as f:
        if f.read(3) != b"\x6c\x1b\x01":
            sys.exit("ERROR: not a SNP-major PLINK .bed")
        while done < L:
            k = min(CH, L - done)
            a = np.frombuffer(f.read(k * bpl), dtype=np.uint8).reshape(k, bpl)
            b = np.unpackbits(a, axis=1, bitorder="little").reshape(k, -1, 2)[:, :n, :]
            g = dos[(b[:, :, 0].astype(np.uint8) + 2 * b[:, :, 1])]
            m = g < 0
            alt[done:done + k] = ((g >= 1) & ~m).astype(np.uint64) @ w
            ref[done:done + k] = ((g <= 1) & ~m).astype(np.uint64) @ w
            miss[done:done + k] = m.astype(np.uint64) @ w
            done += k
    return fam, alt, ref, miss


def mask_of(members, fam):
    m = 0
    for s in members:
        m |= 1 << fam.index(s)
    return np.uint64(m)


def compare_alleles(alt, ref, miss, mask_a, mask_b):
    """Allele counts in the form the published elevation comparison reports them.
    Kept only to check the genotype decoding against those published counts."""
    both = np.uint64(mask_a | mask_b)
    complete = (miss & both) == np.uint64(0)
    a_alt = (alt & mask_a) != np.uint64(0); b_alt = (alt & mask_b) != np.uint64(0)
    a_ref = (ref & mask_a) != np.uint64(0); b_ref = (ref & mask_b) != np.uint64(0)
    in_a = (a_alt & complete).astype(np.int64) + (a_ref & complete).astype(np.int64)
    in_b = (b_alt & complete).astype(np.int64) + (b_ref & complete).astype(np.int64)
    sh = ((a_alt & b_alt & complete).astype(np.int64)
          + (a_ref & b_ref & complete).astype(np.int64))
    A = int(in_a.sum()); B = int(in_b.sum()); S = int(sh.sum())
    return {"sites": int(complete.sum()), "alleles_a": A, "alleles_b": B,
            "shared": S, "private_a": A - S, "private_b": B - S}


def compare(alt, ref, mask_a, mask_b, fixed):
    """Polymorphic sites: a site counts for a group when that group holds both
    alleles. Only sites in the fixed set are considered, and that set does not
    depend on which groups or which individuals are being compared."""
    a_poly = ((alt & mask_a) != np.uint64(0)) & ((ref & mask_a) != np.uint64(0)) & fixed
    b_poly = ((alt & mask_b) != np.uint64(0)) & ((ref & mask_b) != np.uint64(0)) & fixed
    A = int(a_poly.sum()); B = int(b_poly.sum()); S = int((a_poly & b_poly).sum())
    return {"variable_a": A, "variable_b": B,
            "shared": S, "private_a": A - S, "private_b": B - S}


def draw(scheme, members, localities, rng, k=None, nloc=None):
    """One subsample of a group under the named scheme."""
    if scheme == "all":
        return list(members)
    if scheme in ("equal_n", "n13"):
        return [members[i] for i in rng.sample(range(len(members)), k)]
    by = {}
    for s in members:
        by.setdefault(localities[s], []).append(s)
    locs = sorted(by)
    if scheme == "equal_localities":
        locs = [locs[i] for i in rng.sample(range(len(locs)), nloc)]
    ### one individual from each locality in play
    return [by[l][rng.randrange(len(by[l]))] for l in locs]


def fmt(x):
    """Whole numbers stay whole. A mean over draws keeps one decimal, but a
    count from a single draw is exact and should not be written as 1761.0."""
    x = float(x)
    return int(x) if x.is_integer() else round(x, 1)


def pct(vals, p):
    v = sorted(vals)
    if len(v) == 1:
        return v[0]
    i = min(len(v) - 1, max(0, int(round(p / 100.0 * (len(v) - 1)))))
    return v[i]


def main():
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    for f in (PLINK + ".bed", PLINK + ".bim", PLINK + ".fam", KEEP, META,
              f"{POPDIR}/pop_county.txt", f"{POPDIR}/pop_elevation.txt"):
        if not os.path.exists(f):
            sys.exit(f"ERROR: missing {f}")
    keep = [l.strip() for l in open(KEEP) if l.strip()]
    if not keep:
        sys.exit(f"ERROR: {KEEP} is empty")
    cty, elv = {}, {}
    named = set()
    for fn, d in ((f"{POPDIR}/pop_county.txt", cty), (f"{POPDIR}/pop_elevation.txt", elv)):
        for i, line in enumerate(open(fn), start=1):
            line = line.rstrip("\n").replace("\r", "")
            if not line.strip():
                continue
            parts = line.split()
            if len(parts) != 2:
                sys.exit(f"ERROR: {fn} line {i} is not a sample and a group: {line!r}")
            d[parts[0]] = parts[1]; named.add(parts[0])
    localities = {}
    with open(META, newline="") as f:
        for r in csv.DictReader(f):
            localities[r["sample"].strip()] = r["location_ID"].strip()
    absent = [s for s in keep if s not in localities]
    if absent:
        sys.exit(f"ERROR: {len(absent)} individuals have no locality, e.g. {absent[0]}")

    groups = {
        "Riverside":     sorted(s for s in keep if cty.get(s) == "Riverside"),
        "SanDiego":      sorted(s for s in keep if cty.get(s) == "SanDiego"),
        "RiversideHigh": sorted(s for s in keep if cty.get(s) == "Riverside" and elv.get(s) == "high"),
        "RiversideLow":  sorted(s for s in keep if cty.get(s) == "Riverside" and elv.get(s) == "low"),
    }
    for g, m in groups.items():
        if not m:
            sys.exit(f"ERROR: group {g} is empty")
    COMPARISONS = [("Riverside vs San Diego", "Riverside", "SanDiego"),
                   ("Riverside High vs Riverside Low", "RiversideHigh", "RiversideLow")]

    print(f"reading {PLINK}")
    fam, alt, ref, miss = load_bitmasks(PLINK)
    print(f"  {len(fam)} individuals, {len(alt):,} sites")
    for g, m in groups.items():
        bad = [s for s in m if s not in fam]
        if bad:
            sys.exit(f"ERROR: {len(bad)} members of {g} are not in the fileset, e.g. {bad[0]}")
    unknown = sorted(named - set(fam))
    if unknown:
        sys.exit(f"ERROR: {len(unknown)} individuals named in the population files are not "
                 f"in {PLINK}, e.g. {unknown[0]}")

    if SELFCHECK:
        hi = sorted(s for s in keep if elv.get(s) == "high")
        lo = sorted(s for s in keep if elv.get(s) == "low")
        r = compare_alleles(alt, ref, miss, mask_of(hi, fam), mask_of(lo, fam))
        want = {"sites": 5543897, "alleles_a": 9654555, "alleles_b": 10976437,
                "shared": 9543198, "private_a": 111357, "private_b": 1433239}
        bad = {k: (r[k], v) for k, v in want.items() if r[k] != v}
        if bad:
            for k, (got, exp) in bad.items():
                print(f"  ERROR: {k} is {got:,}, the published count is {exp:,}")
            sys.exit("ERROR: does not reproduce the published elevation counts")
        print("  genotype decoding reproduces the published allele counts exactly")

    fixed = (miss == np.uint64(0))
    NFIX = int(fixed.sum())
    print(f"\nfixed site set: {NFIX:,} of {len(alt):,} sites have a genotype in all "
          f"{len(fam)} individuals ({100*NFIX/len(alt):.2f}%)")
    if NFIX == 0:
        sys.exit("ERROR: no site is called in every individual")

    ### locality composition, written out because it is what the schemes answer
    print("\nlocality composition:")
    with open(LOCOUT, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["group", "n_individuals", "n_localities", "individuals_per_locality"])
        for g, m in groups.items():
            cnt = {}
            for s in m:
                cnt[localities[s]] = cnt.get(localities[s], 0) + 1
            sizes = sorted(cnt.values(), reverse=True)
            print(f"  {g:14s} n={len(m):2d}  localities={len(cnt):2d}  per locality {sizes}")
            w.writerow([g, len(m), len(cnt), " ".join(map(str, sizes))])

    rng = random.Random(SEED)
    rows = []; dirs = []
    for label, ga, gb in COMPARISONS:
        A, B = groups[ga], groups[gb]
        LA = len({localities[s] for s in A}); LB = len({localities[s] for s in B})
        schemes = [("all", None, None, 1),
                   ("equal_n", min(len(A), len(B)), None, NDRAW),
                   ("n13", N13, None, NDRAW),
                   ("one_per_locality", None, None, NDRAW),
                   ("equal_localities", None, min(LA, LB), NDRAW)]
        print(f"\n=== {label} ===")
        for scheme, k, nloc, ndraw in schemes:
            if k is not None and (len(A) < k or len(B) < k):
                print(f"  {scheme}: skipped, a group holds fewer than {k}")
                continue
            acc = {key: [] for key in ("variable_a", "variable_b", "shared", "private_a", "private_b")}
            na = nb = la = lb = 0
            more_a = 0
            for _ in range(ndraw):
                sa = draw(scheme, A, localities, rng, k, nloc)
                sb = draw(scheme, B, localities, rng, k, nloc)
                na, nb = len(sa), len(sb)
                la = len({localities[s] for s in sa}); lb = len({localities[s] for s in sb})
                r = compare(alt, ref, mask_of(sa, fam), mask_of(sb, fam), fixed)
                for key in acc:
                    acc[key].append(r[key])
                if r["private_a"] > r["private_b"]:
                    more_a += 1
            mean = {key: sum(v) / len(v) for key, v in acc.items()}
            sh_a = 100 * mean["shared"] / mean["variable_a"] if mean["variable_a"] else float("nan")
            sh_b = 100 * mean["shared"] / mean["variable_b"] if mean["variable_b"] else float("nan")
            print(f"  {scheme:18s} {ga} n={na} ({la} localities), {gb} n={nb} ({lb}), {ndraw} draws")
            print(f"    {ga:14s} variable {mean['variable_a']:>11,.0f}  private {mean['private_a']:>10,.0f}  shared {sh_a:5.1f}%")
            print(f"    {gb:14s} variable {mean['variable_b']:>11,.0f}  private {mean['private_b']:>10,.0f}  shared {sh_b:5.1f}%")
            if ndraw > 1:
                print(f"    private {ga} exceeds {gb} in {100*more_a/ndraw:.0f}% of draws; "
                      f"private {ga} 5th to 95th {pct(acc['private_a'],5):,.0f} to {pct(acc['private_a'],95):,.0f}")
            for g, sfx, n, L, shp in ((ga, "_a", na, la, sh_a), (gb, "_b", nb, lb, sh_b)):
                rows.append((label, g, scheme, n, L, ndraw,
                             fmt(mean["variable" + sfx]), fmt(pct(acc["variable" + sfx], 5)), fmt(pct(acc["variable" + sfx], 95)),
                             fmt(mean["shared"]), fmt(pct(acc["shared"], 5)), fmt(pct(acc["shared"], 95)),
                             fmt(mean["private" + sfx]), fmt(pct(acc["private" + sfx], 5)), fmt(pct(acc["private" + sfx], 95)),
                             round(shp, 2), "FALSE" if scheme == "all" else "TRUE", NFIX))
            dirs.append((label, scheme, ndraw, ga, gb, round(100 * more_a / ndraw, 1)))

    tmp = OUT + ".tmp"
    with open(tmp, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["comparison", "group", "scheme", "n_individuals", "n_localities", "n_draws",
                    "n_variable", "n_variable_p05", "n_variable_p95",
                    "n_shared", "n_shared_p05", "n_shared_p95",
                    "n_private", "n_private_p05", "n_private_p95",
                    "pct_shared", "subsampled", "n_sites_fixed"])
        for r in rows:
            w.writerow(r)
    os.replace(tmp, OUT)
    with open(DIROUT, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["comparison", "scheme", "n_draws", "group_a", "group_b",
                    "pct_draws_group_a_more_private"])
        for r in dirs:
            w.writerow(r)
    print(f"\nWrote {OUT} ({len(rows)} rows), {DIROUT}, {LOCOUT}")
    print(f"seed {SEED}, {NDRAW} draws per scheme")


if __name__ == "__main__":
    main()
