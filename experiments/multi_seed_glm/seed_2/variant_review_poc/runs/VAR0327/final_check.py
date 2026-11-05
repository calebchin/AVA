"""Final check for VAR0327: exact per-base counts at offset 0 and +1,
co-occurrence of the two changed bases per read, and read-length/fragment stats.
Scratch script in this run's private workdir.
"""
import os
import sys
from collections import Counter

_WORKDIR = os.path.dirname(os.path.abspath(__file__))
_SCRIPTS = os.path.abspath(os.path.join(_WORKDIR, "..", "..", "scripts"))
sys.path.insert(0, _SCRIPTS)
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM = "chr5"
P0 = 77993444 - 1  # 0-based


def base_at(r, refp):
    for qp, rp in r.get_aligned_pairs(matches_only=True, with_seq=False):
        if rp == refp:
            return r.query_sequence[qp]
    return None


def pileup_counts(f, refp_list):
    res = {p: Counter() for p in refp_list}
    frag = {p: set() for p in refp_list}
    for r in f.fetch(CHROM, min(refp_list), max(refp_list) + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        for p in refp_list:
            b = base_at(r, p)
            if b is None:
                continue
            res[p][b] += 1
            frag[p].add(r.reference_start)
        if r.is_duplicate:
            continue
    return res, frag


def cooc(f):
    c = Counter()
    for r in f.fetch(CHROM, P0 - 1, P0 + 3):
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        b0 = base_at(r, P0)
        b1 = base_at(r, P0 + 1)
        if b0 is None:
            c["covers_key1_only", b1] += 1
        else:
            c[(b0, b1)] += 1
    return c


for name, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    for attempt in range(5):
        try:
            f = opener()
            res, frag = pileup_counts(f, [P0, P0 + 1])
            f.close()
            break
        except (OSError, IOError) as e:
            print(f"[{name}] retry {attempt}: {e}", flush=True)
            if attempt == 4:
                raise
    print(f"== {name} ==")
    for label, p in (("key0 (variant C)", P0), ("key1 (adjacent C, pos 77993445)", P0 + 1)):
        d = sum(res[p].values())
        print(f"  {label}: {dict(res[p])} depth={d} distinct_frag_starts={len(frag[p])}")
    f = opener()
    c = cooc(f)
    f.close()
    print("  per-read co-occurrence (base@key0, base@key1):")
    for k, v in sorted(c.items(), key=lambda x: -x[1]):
        print(f"    {k}: {v}")