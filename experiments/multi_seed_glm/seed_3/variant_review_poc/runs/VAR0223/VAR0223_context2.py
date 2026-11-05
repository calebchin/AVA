"""VAR0223 corrected per-position observed-base counts vs reference base.
Directly compares observed base to the with_seq reference base per aligned pair,
tally by sample/position/strand. Focus: the locus and pos 119669630 (A>C seen in
all alt reads) and the +/-120bp neighborhood.
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM, POS, REF, ALT = "chr6", 119669708, "C", "T"

def tally(bf):
    pile = {}
    for r in bf.fetch(CHROM, POS - 130, POS + 129):
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        strand = "-" if r.is_reverse else "+"
        for q, refpos, rb in r.get_aligned_pairs(with_seq=True):
            if q is None or refpos is None or rb is None:
                continue
            if not (POS - 130 <= refpos + 1 <= POS + 129):
                continue
            qb = r.query_sequence[q].upper()
            d = pile.setdefault(refpos + 1, {"ref": rb.upper(), "counts": collections.Counter(),
                                             "strand": collections.defaultdict(collections.Counter)})
            d["counts"][qb] += 1
            d["strand"][strand][qb] += 1
    return pile

bt = bam_access.open_tumor()
bn = bam_access.open_normal()
pt = tally(bt)
pn = tally(bn)

def summarize(name, pile):
    print(f"==== {name}")
    # positions where observed consensus != reference base (systematic diff), and noisy positions
    sysdiff, noisy = [], []
    for p in sorted(pile):
        d = pile[p]
        ref = d["ref"]
        tot = sum(d["counts"].values())
        top, topn = d["counts"].most_common(1)[0]
        if top != ref and topn / tot > 0.9:
            sysdiff.append((p, ref, top, topn, tot))
        nonref = sum(v for k, v in d["counts"].items() if k != ref)
        if 1 <= nonref <= max(2, int(0.2 * tot)) or (0 < nonref <= 15 and p != POS):
            noisy.append((p, ref, dict(d["counts"]), tot, {s: dict(c) for s, c in d["strand"].items()}))
    print(f"systematic-diff positions (consensus != ref in >90% reads): {len(sysdiff)}")
    for e in sysdiff[:15]:
        print("   ", e)
    print(f"noisy positions (some reads differ from ref; excluding locus): {len(noisy)}")
    for e in noisy[:25]:
        print("   pos", e[0], "ref", e[1], "counts", e[2], "cov", e[3], "by strand", e[4])
    # focus positions
    for p in (POS - 78, POS - 1 + 1, POS):
        pass
    for p in (119669630, POS):
        d = pile.get(p)
        if d:
            print(f"FOCUS pos {p}: ref={d['ref']} counts={dict(d['counts'])} by strand="
                  f"{{s: dict(c) for s, c in d['strand'].items()}}")

summarize("TUMOR", pt)
summarize("NORMAL", pn)
print("locus ref base (tumor with_seq):", pt.get(POS, {}).get("ref"), "| pos119669630 ref:", pt.get(119669630, {}).get("ref"))