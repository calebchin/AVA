"""Corrected checks for VAR0119 chr5:161359373 A>T.

1. Per-alt-read: every mismatch vs the local read-consensus (window +/-40bp),
   with position offset, consensus base, read base, and that base's BQ.
2. Same for a sample of REF reads sharing the same read lengths/starts, as a
   baseline of how many mismatches typical reads carry in this window.
3. Context sequence (consensus, + strand reference orientation) pos-25..pos+25.
Access strictly via bam_access open_tumor()/open_normal().
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS = "chr5", 161359373
ZERO = POS - 1
W = 40

def load(bam):
    reads = [r for r in bam.fetch(CHROM, ZERO - W, ZERO + W + 1)
             if not (r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail or r.is_unmapped)]
    cols = collections.defaultdict(collections.Counter)
    perread = {}
    for r in reads:
        strand = "-" if r.is_reverse else "+"
        d = {}
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp is None or qp is None or not (ZERO - W <= rp <= ZERO + W):
                continue
            q = r.query_qualities[qp]
            if q is None or q <= 0:
                continue
            b = r.query_sequence[qp]
            cols[rp][b] += 1
            d[rp] = (b, q)
        perread[(r.query_name, strand)] = dict(cigar=r.cigarstring, mq=r.mapping_quality, d=d, start=r.reference_start)
    consensus = {rp: c.most_common(1)[0][0] for rp, c in cols.items()}
    return reads, cols, consensus, perread

treads, tcols, tcons, tper = load(open_tumor())

ctx = "".join(tcons.get(ZERO + i, "?") for i in range(-25, 26))
print("CONTEXT pos-25..pos+25 (variant at center, offset 25):", ctx)

def mismatches(d, strand):
    """mismatch list vs consensus; offsets relative to variant site."""
    out = []
    for rp, (b, q) in sorted(d.items()):
        c = tcons.get(rp)
        if c is None:
            continue
        comp = b  # pysam query_sequence is already in forward-reference orientation
        cb = c
        if b != cb:
            out.append(dict(off=rp - ZERO, read_base_fwd_equiv=comp,
                            consensus_fwd=cb, bq=q, is_variant_site=(rp == ZERO)))
    return out

print("\n=== ALT reads ===")
for key, info in tper.items():
    if info["d"].get(ZERO, (None,))[0] == "T":
        print(key, "cigar", info["cigar"], "mq", info["mq"], "start", info["start"])
        for m in mismatches(info["d"], key[1]):
            print("   ", m)

print("\n=== REF-read mismatch baseline (counts vs consensus, excluding variant site) ===")
cnt = collections.Counter()
per_read = []
for key, info in tper.items():
    if info["d"].get(ZERO, (None,))[0] != "A":
        continue
    ms = mismatches(info["d"], key[1])
    ms = [m for m in ms if not m["is_variant_site"]]
    cnt[len(ms)] += 1
    if ms:
        per_read.append((key[0], key[1], [(m["off"], m["read_base_fwd_equiv"], m["bq"]) for m in ms]))
print("distribution of extra-mismatch counts among REF reads:", dict(sorted(cnt.items())))
print("REF reads with >=1 extra mismatch (name, strand, [(off, base, bq)]):")
for row in per_read:
    print("   ", row)

print("\n=== pileup at the 3 sites where ALT reads carry extra mismatches (-2,-1,+3) ===")
for off in (-3, -2, -1, 1, 2, 3):
    rp = ZERO + off
    c = tcols.get(rp)
    if c:
        print(f"   off={off:+d} consensus={tcons.get(rp)} counts={dict(c)}")