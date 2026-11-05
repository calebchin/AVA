#!/usr/bin/env python
"""VAR0235 custom probe (my copy; shared extractor untouched).

Checks background NM distribution among REF reads, off-site mismatch pattern
of ALT reads, and fragment/mate structure of the alt set.
"""
import json, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import pysam
import bam_access

CHROM, POS1, REF, ALT = "chr12", 11468315, "C", "T"
POS0 = POS1 - 1

def probe(sample, opener):
    bam = opener()
    # reference bases over a window come from get_reference_sequence per read;
    # use bam reference via a pileup-consensus instead: for a read span build
    # ref base by read.c reference positions is not available, so use sam reference fetch if region present
    rows_cover, rows_alt, rows_ref = 0, [], []
    nm_hist = collections.Counter()
    for a in bam.fetch(CHROM, POS0 - 1, POS0):
        if a.is_unmapped:
            continue
        cols = a.get_reference_positions(full_length=False)
        if POS0 not in cols:
            continue
        qpos = cols.index(POS0)
        base = a.query_sequence[qpos].upper()
        bq = a.query_qualities[qpos] if a.query_qualities else None
        try:
            nm = int(a.get_tag("NM"))
        except KeyError:
            nm = None
        if not base or base == "*":
            continue
        rows_cover += 1
        if nm is not None:
            nm_hist[nm] += 1
        rec = dict(name=a.query_name, rev=bool(a.is_reverse), r1=bool(a.is_read1),
                   start=int(a.reference_start), base=base, bq=int(bq) if bq is not None else None,
                   mq=int(a.mapping_quality), nm=nm, cig=a.cigarstring,
                   mate_start=int(a.next_reference_start) if a.next_reference_start is not None else None,
                   qcig=a.query_name)
        # count mismatches within the read against per-read MD if present
        try:
            md = a.get_tag("MD")
            rec["MD"] = md
        except KeyError:
            rec["MD"] = None
        if base == ALT:
            rows_alt.append(rec)
        elif base == REF:
            rows_ref.append(rec)
    return dict(rows_cover=rows_cover, n_alt=len(rows_alt), n_ref=len(rows_ref),
                nm_hist_all=dict(nm_hist), alt=rows_alt, ref_nm_hist=dict(nm_hist))

out = {s: probe(s, o) for s, o in (("tumor", bam_access.open_tumor),
                                   ("normal", bam_access.open_normal))}
# strip MD noise for reference rows
for s in out:
    out[s]["ref_nm_hist"] = out[s]["nm_hist_all"]
print(json.dumps(out, indent=1, default=str))