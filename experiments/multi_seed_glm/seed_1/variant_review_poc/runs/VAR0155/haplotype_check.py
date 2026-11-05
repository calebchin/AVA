#!/usr/bin/env python
"""VAR0155: qname-level co-occurrence of A at 30647176 / 30647180 / 30647185 in tumor and normal."""
import sys
from collections import defaultdict
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

SITES = [30647176, 30647180, 30647185]

def cooccur(bam, tag):
    per_read = defaultdict(dict)
    for p in SITES:
        for col in bam.pileup("chr5", p - 1, p, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != p - 1:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                    continue
                qp = pr.query_position
                if qp is None or aln.query_sequence is None:
                    continue
                b = aln.query_sequence[qp].upper()
                bq = int(aln.query_qualities[qp]) if aln.query_qualities else None
                per_read[aln.query_name][p] = (b, bq, aln.is_reverse, int(aln.reference_start) + 1)
    print(f"--- {tag} ---")
    for p in SITES:
        a = [(q, v) for q, v in per_read.items() if v.get(p, (None,))[0] == "A"]
        print(f"  A at {p}: {len(a)} reads; qnames={[q[-20:] for q, _ in a]}; starts={sorted({v[p][3] for _, v in a})}; revs={[v[p][2] for _, v in a]}; bqs={[v[p][1] for _, v in a]}")
    # how many reads span all three sites
    span = [q for q, v in per_read.items() if all(p in v for p in SITES)]
    full = [q for q in span if all(per_read[q].get(p, (None,))[0] == "A" for p in SITES)]
    print(f"  reads spanning all 3 sites: {len(span)}; showing A at all 3: {len(full)}")
    for q in sorted(set(span)):
        print(f"    {q[-25:]}: " + " | ".join(
            f"{p}:{per_read[q].get(p, ('-',))[0]}/bq{per_read[q].get(p, ('-', None))[1]}" for p in SITES))

bt = bam_access.open_tumor(); cooccur(bt, "TUMOR"); bt.close()
bn = bam_access.open_normal(); cooccur(bn, "NORMAL"); bn.close()