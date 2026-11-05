#!/usr/bin/env python
"""VAR0322 follow-up: are the alt reads the same reads that carry the local
flanking T-mismatches? Dump per-read bases over 150918412-150918422 plus per-read
mismatch positions for every tumor read spanning the locus."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS = "chr7", 150918417
P0, P1 = POS - 6, POS + 5  # 0-based window 150918411..150918422

bam = bam_access.open_tumor()
rows = []
for col in bam.pileup(CHROM, P0, P1, truncate=False, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        if pr.query_position is None or aln.query_sequence is None:
            continue
        p1 = col.reference_pos + 1
        b = aln.query_sequence[pr.query_position].upper()
        q = int(aln.query_qualities[pr.query_position]) if aln.query_qualities is not None else None
        d = rows_col = None
        rec = next((r for r in rows if r["name"] == aln.query_name and r["strand"] == ("-" if aln.is_reverse else "+")), None)
        if rec is None:
            rec = dict(name=aln.query_name, strand="-" if aln.is_reverse else "+",
                       nm=(int(aln.get_tag("NM")) if aln.has_tag("NM") else None),
                       bq_profile=[], bases={})
            rows.append(rec)
        rec["bases"][p1] = b
        rec["bq_profile"].append(q)

print(f"reads spanning window: {len(rows)}")
ALT = [r for r in rows if r["bases"].get(POS) == "T"]
expected = {150918412: "T", 150918413: "T", 150918414: "T", 150918415: "T",
            150918416: "C", 150918417: "A", 150918418: "T", 150918419: "G",
            150918420: "T", 150918421: "T", 150918422: "T"}
for r in ALT:
    mis = {p: b for p, b in r["bases"].items() if expected.get(p) and b != expected[p]}
    print(" ALT-read", r["strand"], "NM=", r["nm"], "window_mismatches=", mis)
others = [r for r in rows if r["bases"].get(POS) == "A"]
flank_mis = []
for r in others:
    mis = {p: b for p, b in r["bases"].items() if p != POS and expected.get(p) and b != expected[p]}
    if mis:
        flank_mis.append((r["strand"], r["name"], r["nm"], mis))
print("REF reads with flanking mismatches in window:", len(flank_mis))
for fm in flank_mis:
    print(" ", fm[0], fm[2], fm[3])
bam.close()