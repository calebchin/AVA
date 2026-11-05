#!/usr/bin/env python
"""VAR0228 supplemental 6: resolve the MD-vs-pileup discrepancy at 17037897.
For every primary read at 0-based column 17037896 (1-based 17037897): qname,
raw base, MD, whether MD's match-runs cover this column, and for our alt reads
a qpos window printout. Uses only the two alignment files via bam_access.
No verdict emitted.
"""
import argparse, json, re, sys
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

COL0 = 17037896  # 0-based; = 1-based 17037897
bam = bam_access.open_tumor()

reads_out = []
for col in bam.pileup("chr22", COL0, COL0 + 1, truncate=True, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != COL0:
        continue
    print("pileup column reference_pos(0-based):", col.reference_pos,
          "1-based:", col.reference_pos + 1, "npileups:", col.n)
    for pr in col.pileups:
        aln = pr.alignment
        q = pr.query_position
        base = aln.query_sequence[q].upper() if (q is not None and aln.query_sequence) else None
        md = aln.get_tag("MD") if aln.has_tag("MD") else None
        # does MD's match run cover COL0?
        covered = None
        if md:
            pos = aln.reference_start
            covered = False
            for tok in re.finditer(r"(\d+)|([ACGTN])|(\^[A-Z]+)", md):
                if tok.group(1):
                    if pos <= COL0 < pos + int(tok.group(1)):
                        covered = True
                    pos += int(tok.group(1))
                elif tok.group(3):
                    pos += len(tok.group(3)) - 1
                else:
                    if pos == COL0:
                        covered = "MD_sub_here"
                    pos += 1
        reads_out.append(dict(qname=aln.query_name, rev=aln.is_reverse,
                              mapq=aln.mapping_quality, base=base, md=md,
                              md_covers_col=covered, start0=aln.reference_start))

alt_names = {"K00139:315:HKKFGBBXX:3:1128:8785:15662",
             "K00139:315:HKKFGBBXX:3:2120:12053:3180",
             "K00139:315:HKKFGBBXX:3:2121:12215:21639"}
detail = {}
for aln in bam.fetch("chr22", COL0 - 20, COL0 + 210):
    if aln.query_name in alt_names and (aln.reference_start, aln.is_reverse) in [
            (r["start0"], r["rev"]) for r in reads_out if r["qname"] == aln.query_name]:
        seq = aln.query_sequence
        pairs = [(q, r) for q, r, s in aln.get_aligned_pairs(with_seq=True)
                 if q is not None and r is not None]
        win = []
        for q, r in pairs:
            if COL0 - 3 <= r <= COL0 + 3 or r in (17037972,):
                win.append(dict(qpos=q, ref0=r, ref1=r + 1,
                                read_base=seq[q].upper()))
        detail[aln.query_name] = dict(start0=aln.reference_start,
                                      md=aln.get_tag("MD") if aln.has_tag("MD") else None,
                                      window=win)
bam.close()
out = dict(column_reads=reads_out, alt_read_windows=detail)
with open("supp_resolve.json", "w") as fh:
    json.dump(out, fh, indent=2, default=str)
print(json.dumps(out, indent=2, default=str))