#!/usr/bin/env python
"""Deep-dive 3 for VAR0081: compare end_dist/NM/context of alt vs ref reads at the site."""
import sys, json
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS, REF, ALT = "chr7", 105598606, "G", "T"
POS0 = POS - 1            # 0-based site = 105598605; 1-based site = 105598606

def md_positions(md, start1, end1):
    if not md:
        return []
    mism = []
    p = start1
    num = ""
    skip_del = False
    for ch in md:
        if ch.isdigit():
            num += ch
        else:
            p += int(num) if num else 0
            num = ""
            if ch == "^":
                # the following letters are deleted ref bases; they do NOT advance beyond that
                skip_del = True
                continue
            if skip_del:
                # deleted ref base letters consumed one at a time (positions advanced below)
                skip_del = False
                mism.append(p)
                p += 1
                continue
            mism.append(p)
            p += 1
    return mism

out = {}
for sample in ("tumor", "normal"):
    bam = bam_access.open_tumor() if sample == "tumor" else bam_access.open_normal()
    rows = []
    for r in bam.fetch(CHROM, POS0 - 1, POS0 + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_qcfail or r.reference_end is None:
            continue
        if not (r.reference_start <= POS0 < r.reference_end):
            continue
        pairs = r.get_aligned_pairs()
        qpos = None
        for qp, rp in pairs:
            if rp == POS0:
                qpos = qp
                break
        if qpos is None:
            continue
        base = r.query_sequence[qpos].upper()
        bq = r.query_qualities[qpos] if r.query_qualities else None
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        md = r.get_tag("MD") if r.has_tag("MD") else None
        mis = md_positions(md, r.reference_start + 1, r.reference_end) if md else None
        # positions of OTHER mismatches relative to site (1-based site)
        other = [m - POS for m in mis if m != POS] if mis is not None else []
        sc = sum(l for op, l in (r.cigartuples or []) if op == 4)
        rows.append(dict(
            base=base, bq=bq, strand="-" if r.is_reverse else "+",
            r1=r.is_read1, mapq=r.mapping_quality,
            dist_from_right=(r.reference_end - 1) - POS0,      # bp between site and right read end (0-based)
            dist_from_left=POS0 - r.reference_start,
            nm=nm, softclip=sc, start=r.reference_start + 1,
            other_mis=other, cig=r.cigarstring,
        ))
    bam.close()
    alt = [x for x in rows if x["base"] == ALT]
    ref = [x for x in rows if x["base"] == REF]
    oth = [x for x in rows if x["base"] not in (REF, ALT)]
    out[sample] = dict(
        n=len(rows), n_alt=len(alt), n_ref=len(ref), n_oth=len(oth),
        fwd_ref_dist_right=sorted(x["dist_from_right"] for x in ref if x["strand"] == "+"),
        rev_ref_dist_right=sorted(x["dist_from_right"] for x in ref if x["strand"] == "-"),
        alt_dist_right=sorted(x["dist_from_right"] for x in alt),
        alt_dist_left=sorted(x["dist_from_left"] for x in alt),
        ref_frac_right_le30_ref=round(sum(1 for x in ref if x["dist_from_right"] <= 30) / max(len(ref), 1), 3),
        reads=rows,
    )
print(json.dumps(out, indent=1, default=str))