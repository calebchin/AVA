#!/usr/bin/env python
"""Extra: NM distribution at locus (tumor+normal) and alt-read mismatch positions
derived against a consensus built from NORMAL reads spanning 151032938-151033069."""
import sys, os, json
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

POS = 151033065
POS0 = POS - 1
CHROM = "chr1"
S, E = 151032938, 151033069  # 1-based span of the alt read

# consensus from normal
ninf = open_normal()
cov = {r: Counter() for r in range(S, E + 1)}
for rec in ninf.fetch(CHROM, S - 1, E):
    if rec.is_unmapped or rec.is_secondary or rec.is_supplementary or rec.is_duplicate:
        continue
    if rec.query_sequence is None:
        continue
    qseq = rec.query_sequence.upper()
    for qp, rp in rec.get_aligned_pairs(matches_only=True):
        if S <= rp + 1 <= E and qp < len(qseq):
            cov[ rp + 1 ][qseq[qp]] += 1
ninf.close()
consensus = {}
for r in range(S, E + 1):
    c = cov[r]
    consensus[r] = c.most_common(1)[0][0] if c else "N"
cons_seq = "".join(consensus[r] for r in range(S, E + 1))

out = {"consensus_normal_pm": cons_seq, "alt_read_mismatches_vs_normal_consensus": [],
       "nm_distribution": {}}

tinf = open_tumor()
for label in ("tumor",):
    nms = []
    for rec in tinf.fetch(CHROM, POS0, POS0 + 1):
        if rec.is_unmapped or rec.is_secondary or rec.is_supplementary or rec.is_duplicate:
            continue
        nm = rec.get_tag("NM") if rec.has_tag("NM") else None
        alt = None
        pairs = dict((rp, qp) for qp, rp in rec.get_aligned_pairs() if qp is not None)
        qp = pairs.get(POS0)
        if qp is not None and rec.query_sequence:
            alt = rec.query_sequence[qp].upper()
        nms.append({"alt_base": alt, "nm": nm, "strand": "-" if rec.is_reverse else "+",
                    "mapq": rec.mapping_quality})
    out["nm_distribution"][label] = nms

# mismatch positions of the alt read against normal consensus
for rec in tinf.fetch(CHROM, S - 1, E):
    if rec.is_secondary or rec.is_supplementary or rec.is_duplicate or rec.is_unmapped:
        continue
    pairs = dict((rp, qp) for qp, rp in rec.get_aligned_pairs() if qp is not None)
    if POS0 not in pairs:
        continue
    qp0 = pairs[POS0]
    if rec.query_sequence and qp0 < len(rec.query_sequence) and rec.query_sequence[qp0].upper() == "C":
        qseq = rec.query_sequence.upper()
        mms = []
        for qp, rp in rec.get_aligned_pairs(matches_only=True):
            r1 = rp + 1
            if S <= r1 <= E and qp < len(qseq) and qseq[qp] != consensus[r1]:
                mms.append({"pos_1based": r1, "offset_vs_locus": r1 - POS,
                            "read_base": qseq[qp], "consensus": consensus[r1]})
        out["alt_read_mismatches_vs_normal_consensus"] = mms
tinf.close()

path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "VAR0139_nm_detail.json")
with open(path, "w") as fh:
    json.dump(out, fh, indent=2)
print(json.dumps(out, indent=2))