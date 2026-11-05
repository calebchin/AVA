#!/usr/bin/env python
"""Second custom view for VAR0111: window-level context.
- per-position consensus + non-consensus counts in +/-10bp of chr1:28190250 (tumor & normal)
- read-start histogram near the locus vs starts of alt reads
- softclip/indel/insertion density in +/-30bp window (nearby indel would explain softclipped alt reads)
"""
import sys, json, collections
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr1", 28190250
W = 10
POS0 = POS1 - 1

for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    # per-position pileup counts over window
    pos_counts = {}
    softclip_starts = collections.Counter()
    indel_events = []
    start_hist = collections.Counter()
    alt_start_hist = collections.Counter()
    for col in bam.pileup(CHROM, POS0 - W, POS0 + W + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        cnt = collections.Counter()
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            if pr.is_del or pr.is_refskip:
                cnt[("DEL", None)] += 1
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else 0
            cnt[b] += 1
        pos_counts[p + 1] = cnt
    # indels and softclips in wider window via fetch
    for aln in bam.fetch(CHROM, POS0 - 30, POS0 + 31):
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
            continue
        start_hist[aln.reference_start] += 1
        ct = aln.cigartuples or []
        if sum(l for op, l in ct if op == 4) > 0:
            softclip_starts[(aln.reference_start, aln.is_reverse)] += 1
        for op, l in ct:
            if op in (1, 2):
                indel_events.append((aln.reference_start, op, l))
    print("=====", name)
    for p in sorted(pos_counts):
        cnt = pos_counts[p]
        tot = sum(v for v in cnt.values())
        top, topn = cnt.most_common(1)[0][0], cnt.most_common(1)[0][1]
        others = {k: v for k, v in cnt.items() if not (isinstance(k, str) and k == top)}
        marker = "  <-- LOCUS" if p == POS1 else ""
        print(f"  pos {p}: n={tot} top={top}({topn}) others={others}{marker}")
    starts_around = {s: c for s, c in start_hist.items() if POS1 - 12 <= s + 1 <= POS1 + 5}
    print("  start hist near locus (1-based starts):", dict(sorted(starts_around.items())))
    print("  softclipped reads near locus:", dict(list(softclip_starts.items())[:30]))
    print("  indel events in +/-30bp:", indel_events)
    bam.close()