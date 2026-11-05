#!/usr/bin/env python
"""Deep-dive #2 for VAR0047: MD-tag-based mismatch haplotypes + ref-read baseline."""
import os, sys, json
import statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
import pysam, re

CHROM, POS1, REF, ALT = "chr8", 70554019, "A", "T"
POS0 = POS1 - 1
W = 50

def md_mismatches(md, cigar, pos0):
    """Decode MD into genome-position mismatches (1-based positions)."""
    out = []
    if md is None:
        return out, None
    s = md
    # strip deletions and insertion markers for mismatch parsing
    pattern = re.compile(r"(\d+)|(?:\^([ACGTNacgtn]+))|([ACGTacgt])")
    refpos = pos0
    for m in pattern.finditer(s):
        num, dele, mm = m.groups()
        if num:
            refpos += int(num)
        elif dele:
            refpos += len(dele)
        elif mm:
            out.append(dict(pos1=refpos + 1, ref=mm.upper()))
            refpos += 1
    return out, s

report = {}
for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            qpos = pr.query_position
            if a.query_sequence is None or qpos is None:
                continue
            base = a.query_sequence[qpos].upper()
            bq = int(a.query_qualities[qpos]) if a.query_qualities is not None else None
            try:
                md = a.get_tag("MD")
            except KeyError:
                md = None
            try:
                nm = int(a.get_tag("NM"))
            except KeyError:
                nm = None
            try:
                tag = a.get_tag("RG")
            except KeyError:
                tag = None
            # mismatches within +-W of locus, with the alt base flagged
            mm_all, mdstr = md_mismatches(md, a.cigarstring, a.reference_start)
            mm_win = [m for m in mm_all if abs(m["pos1"] - POS1) <= W]
            # annotate observed base for each mismatch via the aligned pairs (build once)
            pairs = list(a.get_aligned_pairs())
            pq = {p: q for p, q in pairs if p is not None and q is not None}
            for m in mm_win:
                q = pq.get(m["pos1"] - 1)
                if q is not None:
                    m["obs"] = a.query_sequence[q].upper()
                m["is_locus"] = (m["pos1"] == POS1)
            rows.append(dict(qname=a.query_name, base=base, bq=bq, mapq=int(a.mapping_quality),
                         rev=bool(a.is_reverse), start1=int(a.reference_start) + 1,
                         mate1=int(a.next_reference_start) + 1, cigar=a.cigarstring,
                         nm=nm, md=mdstr, rg=tag,
                         mm_near=mm_win, n_mm_near=len(mm_win)))
    ref_rows = [r for r in rows if r["base"] == REF]
    alt_rows = [r for r in rows if r["base"] == ALT]
    report[label] = dict(
        n=len(rows), n_ref=len(ref_rows), n_alt=len(alt_rows),
        ref_nm=dict(n=len(ref_rows),
                    mean=round(st.mean([r["nm"] for r in ref_rows if r["nm"] is not None]), 2) if ref_rows else None,
                    med=st.median([r["nm"] for r in ref_rows if r["nm"] is not None]) if ref_rows else None,
                    max=max([r["nm"] for r in ref_rows if r["nm"] is not None], default=None)),
        ref_n_mm_near_mean=round(st.mean([r["n_mm_near"] for r in ref_rows]), 2) if ref_rows else None,
        alt_rows=alt_rows,
        md_tag_present=sum(1 for r in rows if r["md"] is not None) / max(1, len(rows)),
        normal_lowBQ_T=None)
    if label == "normal":
        # count any T (regardless of BQ) at locus including under-BQ20, and their BQs
        tbs = [r["bq"] for r in alt_rows]
        report[label]["normal_alt_all_BQs"] = tbs

print(json.dumps(report, indent=1))