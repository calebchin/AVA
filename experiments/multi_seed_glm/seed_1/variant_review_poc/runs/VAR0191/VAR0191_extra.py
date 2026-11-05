#!/usr/bin/env python
"""Extra read-level views for VAR0191 (private copy; uses shared bam_access helper).

Added features beyond the shared extractor:
  1. flanking context: per-position base counts in window pos-6..pos+6 (tumor),
     to spot homopolymer/low-complexity context and neighboring variants.
  2. read length and query position of each alt read (end_dist is relative to true
     read length, so near-end fraction can be interpreted against read length).
  3. alt-read fragment pairing info: distinct qnames vs distinct starts already
     given; here also mate positions to confirm fragments are distinct.
  4. normal: same context window (to confirm not germline/shared).
"""
import json, os, sys
import statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr7", 116662968  # 1-based
POS0 = POS - 1
W = 6  # +/- window
BASES = "ACGTN"


def window_counts(bam):
    counts = {}
    for col in bam.pileup(CHROM, POS0 - W, POS0 + W + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if not (POS0 - W <= p <= POS0 + W):
            continue
        c = {b: 0 for b in BASES}
        for pr in col.pileups:
            q = pr.query_position
            if q is not None and pr.alignment.query_sequence is not None:
                c[pr.alignment.query_sequence[q].upper()] += 1
        counts[p - POS0] = c  # offset relative to variant pos
    return counts


def alt_read_detail(bam):
    rows = []
    mates = set()
    for read in bam.fetch(CHROM, POS0, POS0 + 1):
        if read.mapping_quality < 1:
            continue
        seq, qual = read.query_sequence, read.query_qualities
        if seq is None:
            continue
        # translate ref pos to query pos via reference positions
        refpos_to_q = {}
        rp = read.reference_start
        for op, l in (read.cigartuples or []):
            if op in (0, 7, 8):
                for i in range(l):
                    refpos_to_q[rp + i] = None
                rp += l
            elif op == 1:
                rp += 0  # handled below via index math
            elif op == 2 or op == 3:
                rp += l
        # simpler: use get_aligned_pairs
        qpos = None
        try:
            for rp, q in read.get_aligned_pairs(with_seq=False):
                if rp == POS0:
                    qpos = q
                    break
        except Exception:
            pass
        base = seq[qpos].upper() if qpos is not None else None
        bq = int(qual[qpos]) if (qpos is not None and qual is not None) else None
        if base == "A":
            rows.append(dict(qname=read.query_name, read_len=read.query_length or len(seq),
                             qpos=qpos, end_dist=min(qpos, read.query_length - 1 - qpos) if qpos is not None else None,
                             bq=bq, mapq=int(read.mapping_quality), is_read1=read.is_read1,
                             is_read2=read.is_read2, mate_start=(read.next_reference_start + 1 if read.next_reference_start is not None else None)))
            mates.add((read.query_name, read.is_read1))
    return rows, mates


report = {}
for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    rep = {"context_window_counts": {}}
    rep["context_window_counts"] = {str(k): v for k, v in sorted(window_counts(bam).items())}
    if name == "tumor":
        rows, mates = alt_read_detail(bam)
        rep["alt_read_detail"] = rows
        rep["alt_distinct_qname_read1"] = len({q for q, r1 in mates if r1})
        rep["alt_distinct_frag_pair_starts"] = len({(q, r1) for q, r1 in mates})
        lens = [r["read_len"] for r in rows]
        rep["alt_read_len"] = dict(n=len(lens), mean=round(st.mean(lens), 1) if lens else None,
                                   median=st.median(lens) if lens else None)
    bam.close()
    report[name] = rep

out = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0191/evidence.json"
with open(out) as f:
    ev = json.load(f)
ev["derived_extra"] = report
with open(out, "w") as f:
    json.dump(ev, f, indent=2)
print(json.dumps(report, indent=2))