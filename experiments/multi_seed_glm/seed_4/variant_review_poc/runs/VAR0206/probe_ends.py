#!/usr/bin/env python
"""Custom probe: investigate read-end clustering and context at chr4:95717649 C>T.

What I want to know beyond the base extractor:
1) Do many reads (ref AND alt) end exactly at variant+1 / variant? Terminal-position
   distribution for all forward reads -> is there a local end-of-read cliff, i.e.
   mapping/quality issue or repetitive context?
2) For each alt read: the 5bp sequence context around the variant base as observed in
   the read, plus full per-read ref_start/end, is_dup, mate info.
3) Fragment-level view: fragment id (query_name), so I can tell molecules from
   mates-of-same-fragment (extractor used ref_start only; mate overlaps could inflate).
4) Position of the alt base within the fragment's insert (leftmost/rightmost clip).
"""
import sys, os, json
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

chrom, pos1, ref, alt = "chr4", 95717649, "C", "T"
pos0 = pos1 - 1

def fragments(bam, label):
    print(f"===== {label} =====")
    end_hist = {}           # read-end reference position -> count (primary nonsup, forward)
    strand_hist = {}
    rows = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            qpos = pr.query_position
            base = aln.query_sequence[qpos].upper() if (qpos is not None and aln.query_sequence) else None
            bq = int(aln.query_qualities[qpos]) if (qpos is not None and aln.query_qualities) else None
            # reference start/end of the aligned block
            rstart = aln.reference_start
            rend = aln.reference_end
            read_end_ref = rend if not aln.is_reverse else rstart + 1  # "nearer end" side is where? use both
            # distance from variant to the read's nearer end in ref coords
            d_to_start = pos1 - rstart          # bp from read left end (ref coords)
            d_to_end = rend - pos1 if rend else None  # bp from variant to read right end (ref coords)
            tag = aln.query_name
            rows.append(dict(
                name=tag, strand=("-" if aln.is_reverse else "+"), base=base, bq=bq,
                mapq=int(aln.mapping_quality), nm=(int(aln.get_tag("NM")) if aln.has_tag("NM") else None),
                rstart=rstart, rend=rend, d_left=d_to_start, d_right=d_to_end,
                dup=bool(aln.is_duplicate), cig=str(aln.cigarstring),
                qlen=aln.query_length, seq=None,
            ))
            # context sequence +-5 around variant within the read
            if qpos is not None and aln.query_sequence is not None:
                s = aln.query_sequence
                lo, hi = qpos - 5, qpos + 6
                ctx = s[max(0, lo):qpos] + "[" + (s[qpos].upper() if qpos is not None else "?") + "]" + s[qpos + 1:hi]
                rows[-1]["ctx"] = ctx
        break
    # dedupe to unique alignments (pileup can list a read once per column; truncated so once)
    for r in rows:
        print(f"{r['name'][:18]:18s} {r['strand']} {r['base']} bq={r['bq']:>3} mq={r['mapq']:>2} "
              f"nm={r['nm']} span={r['rstart']}-{r['rstart']+ (r['qlen'] or 0)} rend={r['rend']} "
              f"dL={r['d_left']} dR={r['d_right']} dup={int(r['dup'])} ctx={r.get('ctx')} "
              f"left={r['cig'][:12]}")

for openf, lab in ((bam_access.open_tumor, "TUMOR"), (bam_access.open_normal, "NORMAL")):
    bam = openf()
    fragments(bam, lab)
    bam.close()