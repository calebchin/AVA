"""Fourth pass for VAR0063: are edge-coincident non-consensus calls a recurring
library artifact in this neighborhood, or unique to chr11:1873867?

For every position in +/-150bp, in both samples, tally the alt (non-consensus)
calls split by whether the position is an alignment EDGE (leftmost/rightmost
aligned base of that read; within 3bp of edge counts as edge-ish) vs internal.
A position whose mismatching support comes mostly/only from edge reads behaves
like our candidate; a recurring family of them => systematic artifact.
"""
import os, sys, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from VAR0063_bam_access import open_tumor, open_normal

CHROM, POS1 = "chr11", 1873867
POS0 = POS1 - 1
W = 150


def base_at(read, p0):
    qpos = read.get_reference_positions()
    for i, rp in enumerate(qpos):
        if rp == p0:
            return read.query_sequence[i], read.query_qualities[i]
    return None, None


for label, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    bam = opener()
    print(f"===== {label} =====")
    reads = list(bam.fetch(CHROM, POS0 - W, POS0 + W))
    cons_c = collections.defaultdict(collections.Counter)
    for r in reads:
        if r.is_secondary or r.is_supplementary:
            continue
        qpos = r.get_reference_positions()
        seq, quals = r.query_sequence, r.query_qualities
        for i, rp in enumerate(qpos):
            if quals[i] >= 30:
                cons_c[rp][seq[i]] += 1
    consensus = {p: c.most_common(1)[0][0] for p, c in cons_c.items() if c.most_common(1)[0][1] >= 5}

    # gather per-position mismatch calls with edge flag & quals
    site = collections.defaultdict(lambda: {"edge": collections.Counter(), "mid": collections.Counter()})
    for r in reads:
        if r.is_secondary or r.is_supplementary:
            continue
        qpos = r.get_reference_positions(full_length=True)
        seq, quals = r.query_sequence, r.query_qualities
        n = len(qpos)
        if not any(rp is not None for rp in qpos):
            continue
        edge0 = min(i for i, rp in enumerate(qpos) if rp is not None)
        edge1 = max(i for i, rp in enumerate(qpos) if rp is not None)
        for i, rp in enumerate(qpos):
            if rp is None or rp not in consensus:
                continue
            b = seq[i]
            if b == consensus[rp]:
                continue
            d = min(i - edge0, edge1 - i)
            tag = "edge" if d <= 2 else "mid"
            site[rp][tag][f"{b}/Q{quals[i]}"] += 1
    print("positions with >=3 non-consensus calls; edge vs mid, with consensus: (positions are var-relative)")
    for p0 in sorted(site):
        d = p0 - POS0
        e = sum(site[p0]["edge"].values())
        m = sum(site[p0]["mid"].values())
        if e + m >= 3:
            mark = "  <-- CANDIDATE" if d == 0 else ""
            print(f"  var{d:+d} cons={consensus[p0]} edge={dict(site[p0]['edge'])} mid={dict(site[p0]['mid'])}{mark}")