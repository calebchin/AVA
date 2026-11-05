#!/usr/bin/env python
"""VAR0087: normal-sample window haplotype check + tumor alt-read mate info."""
import sys, json
SHARED = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts"
sys.path.insert(0, SHARED)
import bam_access

CHROM, POS = "chr3", 75808337
POS0 = POS - 1
CHECK = [75808275, 75808286, 75808289, 75808306, 75808337, 75808404, 75808412,
         75808429, 75808436]
SPANS = 200  # extend pileup region wide enough for reads spanning the site


def wide_modal(bam):
    modal, tallies = {}, {}
    for col in bam.pileup(CHROM, POS0 - SPANS, POS0 + SPANS, truncate=False,
                          stepper="nofilter", max_depth=1_000_000, min_base_quality=0):
        tally = {}
        for pr in col.pileups:
            qpos = pr.query_position
            if qpos is None or pr.alignment.query_sequence is None:
                continue
            b = pr.alignment.query_sequence[qpos].upper()
            tally[b] = tally.get(b, 0) + 1
        if tally:
            modal[col.reference_pos] = max(tally.items(), key=lambda kv: (kv[1], kv[0]))[0]
            tallies[col.reference_pos] = tally
    return modal, tallies


def reads_at(bam, p1):
    """All reads covering position p1 (1-based) with base, mapq, mate info."""
    p0 = p1 - 1
    out = []
    for col in bam.pileup(CHROM, p0, p0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            out.append(dict(qname=aln.query_name,
                            base=aln.query_sequence[qpos].upper(),
                            mapq=aln.mapping_quality, rev=aln.is_reverse,
                            start=aln.reference_start + 1,
                            mate_start=aln.next_reference_start + 1
                            if aln.next_reference_start is not None else None,
                            cigar=aln.cigarstring))
    return out


for tag, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    modal, _ = wide_modal(bam)
    print(f"=== {tag} ===")
    for p1 in CHECK:
        rs = reads_at(bam, p1)
        m = modal.get(p1 - 1)
        dis = [r for r in rs if r["base"] != m]
        print(f" pos {p1} modal={m} depth={len(rs)} disagree={len(dis)}")
        if dis:
            for r in dis[:14]:
                print(f"    {r['base']} mapq={r['mapq']} rev={r['rev']} start={r['start']} "
                      f"mate={r['mate_start']} {r['qname']}")
    bam.close()