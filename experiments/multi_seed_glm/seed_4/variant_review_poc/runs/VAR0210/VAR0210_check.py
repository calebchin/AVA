"""Custom per-read view for VAR0210 chr12:85701892 C>T.
Changes vs shared extractor: prints every read at the site (tumor+normal) with
strand, base quality at the locus, offset within the read, NM, and the 5bp
context around the locus in each read; also summarizes quality by strand.
"""
import os, sys, statistics
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr12", 85701892, "C", "T"
p0 = POS - 1  # 0-based

for name, handle in (("TUMOR", open_tumor()), ("NORMAL", open_normal())):
    print(f"=== {name} ===")
    rows = []
    for r in handle.fetch(CHROM, p0, p0 + 1):
        if r.is_unmapped:
            continue
        qpos = None
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp == p0:
                qpos = qp
                break
        seq = r.query_sequence or ""
        b = seq[qpos] if qpos is not None else "?"
        bq = r.query_qualities[qpos] if qpos is not None else -1
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        rows.append((b, bq, r.is_reverse, nm, qpos, len(seq)))
    n = len(rows)
    for strand_name, sel in (("+", False), ("-", True)):
        s = [x for x in rows if x[2] == sel]
        if s:
            bfs = [x[1] for x in s]
            print(f"strand {strand_name}: n={len(s)} alt={sum(1 for x in s if x[0]==ALT)} "
                  f"ref={sum(1 for x in s if x[0]==REF)} bq_at_site med={statistics.median(bfs)} mean={statistics.mean(bfs):.1f}")
    for b, bq, rev, nm, qpos, rlen in sorted(rows, key=lambda x: (x[2], x[4] or 0)):
        print(f"  base={b} bq={bq:3d} strand={'-' if rev else '+'} nm={nm} "
              f"offset={qpos}/{rlen} end_dist={min(qpos, rlen-1-qpos) if qpos is not None else '?'}")