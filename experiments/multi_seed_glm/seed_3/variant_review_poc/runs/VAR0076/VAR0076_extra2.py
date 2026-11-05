#!/usr/bin/env python
"""VAR0076: compare each alt read against the REF-CONSENSUS built from ref reads
in a +/-30bp window (no reference fasta needed). Counts mismatches per alt read
vs consensus, and flags positions where >=2 alt reads share the same mismatch."
"""
import json, os, sys
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr7", 139487303, "C", "T"
POS0 = POS1 - 1
W = 30

def build(bam):
    ref_cons = {}
    alt_alns = []
    for col in bam.pileup(CHROM, POS0 - W, POS0 + W + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        rpos = col.reference_pos
        votes = []
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            q = pr.query_position
            if q is None or a.query_sequence is None:
                continue
            b = a.query_sequence[q].upper()
            if rpos == POS0:
                if b == REF:
                    votes.append(b)
                elif b == ALT:
                    alt_alns.append(a)
            else:
                votes.append(b)
        if votes:
            b, n = Counter(votes).most_common(1)[0]
            if n >= 5:
                ref_cons[rpos] = b
    out = []
    for a in alt_alns:
        fwd = str(a.get_forward_sequence() or "").upper()
        pairs = a.get_aligned_pairs(matches_only=True)
        mm = []
        for qpos, rpos in pairs:
            if rpos not in ref_cons or qpos is None:
                continue
            qb = fwd[qpos]
            if qb != ref_cons[rpos]:
                mm.append(dict(rpos=rpos + 1, read=qb, cons=ref_cons[rpos],
                               is_site=rpos == POS0))
        out.append(dict(read_end1=a.reference_start + 1,
                        nm=int(a.get_tag("NM")) if a.has_tag("NM") else None,
                        n_mm_vs_consensus=len(mm),
                        mismatches=mm))
    shared = Counter((m["rpos"], m["read"]) for r in out for m in r["mismatches"])
    return dict(n_alt=len(alt_alns),
                consensus_positions=len(ref_cons),
                alt_reads=out,
                shared_mm_positions={f"{p}:{b}": n for (p, b), n in shared.items() if n >= 2})

res = {}
for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    b = opener()
    res[name] = build(b)
    b.close()
print(json.dumps(res, indent=2))
outpath = os.path.join(os.path.dirname(os.path.abspath(__file__)), "VAR0076_extra2.json")
with open(outpath, "w") as fh:
    json.dump(res, fh, indent=2)