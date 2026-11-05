#!/usr/bin/env python
"""Scratch 3: full-read mismatch offsets for tumor/normal alt fragments."""
import sys
from collections import Counter, defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

POS0 = 127619598 - 1
HALF = 160

for key, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    per_read = defaultdict(list)   # qname -> list of (offset, base, modal) ; locus A recorded
    alt_qn, ref_qn = set(), set()
    for col in bam.pileup("chr3", POS0 - HALF, POS0 + HALF + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[pr.query_position].upper()
            bq = int(aln.query_qualities[pr.query_position]) if aln.query_qualities else None
            off = p - POS0
            if off == 0:
                (alt_qn if b == "A" else ref_qn).add(aln.query_name)
                continue
            # modal base at this column computed lazily: collect first, then post-process
            per_read[aln.query_name].append((off, b, bq))
    bam.close()
    # compute modal per column
    colmap = defaultdict(Counter)
    for qn, lst in per_read.items():
        for off, b, bq in lst:
            colmap[off][b] += 1
    print(f"== {key} ==")
    frags = defaultdict(list)
    for qn in sorted(alt_qn):
        mm = []
        for off, b, bq in per_read[qn]:
            m = colmap[off].most_common(1)[0][0]
            if b != m:
                mm.append((off, f"{m}>{b}", bq))
        frags[qn].append(mm)
    for qn, mm in sorted(frags.items(), key=lambda kv: min(o for o, _, _ in kv[1][0]) if kv[1][0] else 0):
        print(f"  frag {qn}: mismatches={mm[0]}")
    print("  (locus alt fragments above; ref-fragment count with extra mismatches:",
          sum(1 for qn in ref_qn if any((per_read[qn][i][1] != colmap[per_read[qn][i][0]].most_common(1)[0][0]) for i in range(len(per_read[qn])))), "/", len(ref_qn), ")")