#!/usr/bin/env python
"""Scratch 2: pileup of nearby positions + BQ of mismatch bases."""
import sys
from collections import Counter, defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

POS0 = 127619598 - 1
for off in (-30, -26, -25, 22):
    p = POS0 + off
    print(f"--- chr3:{p+1} (offset {off}) ---")
    for key, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        cnt = Counter(); bqs = defaultdict(list)
        for col in bam.pileup("chr3", p, p + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != p:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                    continue
                if pr.query_position is None or aln.query_sequence is None:
                    cnt["skip"] += 1
                    continue
                b = aln.query_sequence[pr.query_position].upper()
                cnt[b] += 1
                if aln.query_qualities is not None:
                    bqs[b].append(int(aln.query_qualities[pr.query_position]))
        tot = sum(v for k, v in cnt.items() if not isinstance(k, str))
        print(f"  {key}: counts={dict(cnt)} G-BQ(med)="
              f"{sorted(bqs['G'])[len(bqs['G'])//2] if bqs['G'] else '-'}")
        bam.close()

# Context +-60 for reference reconstruction
bam = bam_access.open_normal()
ctx = {}
for col in bam.pileup("chr3", POS0 - 40, POS0 + 61, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    p = col.reference_pos
    if POS0 - 40 <= p <= POS0 + 60:
        cs = Counter(pr.alignment.query_sequence[pr.query_position].upper()
                     for pr in col.pileups if pr.query_position is not None
                     and not pr.alignment.is_secondary and not pr.alignment.is_supplementary
                     and pr.alignment.query_sequence is not None)
        if cs:
            ctx[p] = cs.most_common(1)[0][0]
bam.close()
s = "".join(ctx.get(p, "N") for p in range(POS0 - 40, POS0 + 61))
print("context:", s)
print("variant at index 40; offset-22 (POS0+22) at index 62")