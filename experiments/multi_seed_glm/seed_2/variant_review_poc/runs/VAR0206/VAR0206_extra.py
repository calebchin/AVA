#!/usr/bin/env python
"""VAR0206 ad-hoc follow-up features (v2, fixed mate matching).

Additions vs the shared extractor:
  A) mate-consistency: for each ALT read, find its paired mate record (same name,
     different reference_start) and report the mate's base at the locus if it spans.
  B) read-position fraction of the ALT base.
  C) local reference context (pos-2..pos+2) rebuilt from spanning reads.
  D) first-in-pair / strand flags of ALT reads.
"""
import json, sys
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM, POS1, REF, ALT = "chr4", 95717649, "C", "T"
POS0 = POS1 - 1

def run(bam, label):
    out = {"label": label, "alt": [], "mate": [], "ctx": {}}
    region = list(bam.fetch(CHROM, max(0, POS0 - 250), POS0 + 250))
    by_name = {}
    for a in region:
        if a.is_secondary or a.is_supplementary or a.is_unmapped:
            continue
        by_name.setdefault(a.query_name, []).append(a)
    # spanning records with base at locus
    span = []
    for a in region:
        if not (a.reference_start <= POS0 < (a.reference_end or 0)):
            continue
        pairs = a.get_aligned_pairs()
        qpos = None
        for ap in pairs:
            if ap[1] == POS0:  # this pysam returns (query_pos, ref_pos)
                qpos = ap[0]
                break
        base = bq = None
        if qpos is not None and a.query_sequence:
            base = a.query_sequence[qpos].upper()
            bq = int(a.query_qualities[qpos]) if a.query_qualities else None
        span.append(dict(a=a, base=base, bq=bq, qpos=qpos))
    # context of reference C (from reads whose base at locus is C)
    ctxs = []
    for s in span:
        if s["base"] != "C":
            continue
        amap = dict((ap[1], ap[0]) for ap in s["a"].get_aligned_pairs())
        c = ""
        for d in (-2, -1, 0, 1, 2):
            qp = amap.get(POS0 + d)
            c += s["a"].query_sequence[qp].upper() if (qp is not None and s["a"].query_sequence) else "?"
        ctxs.append(c)
    from collections import Counter
    out["ctx"] = Counter(ctxs).most_common()
    # ALT reads and their mates
    for s in span:
        if s["base"] != ALT:
            continue
        a = s["a"]
        qlen = a.query_length or len(a.query_sequence)
        rec = dict(name=a.query_name, bq=s["bq"], mapq=a.mapping_quality,
                   is_rev=a.is_reverse, is_read1=a.is_read1,
                   qpos_frac=round(s["qpos"] / max(1, qlen - 1), 3),
                   end_dist=min(s["qpos"], qlen - 1 - s["qpos"]),
                   ref_start=a.reference_start, mate_start=a.next_reference_start,
                   is_dup=bool(a.is_duplicate), nm=a.get_tag("NM") if a.has_tag("NM") else None)
        out["alt"].append(rec)
        mates = [m for m in by_name.get(a.query_name, [])
                 if m.reference_start != a.reference_start and not m.is_secondary and not m.is_supplementary]
        if not mates:
            out["mate"].append(dict(name=a.query_name, mate_found=False))
            continue
        m = mates[0]
        mrec = dict(name=a.query_name, mate_is_rev=m.is_reverse, mate_mapq=m.mapping_quality,
                    mate_start=m.reference_start, mate_ref_end=m.reference_end,
                    mate_first_primer=m.is_read1)
        spans = (m.reference_start or 0) <= POS0 < (m.reference_end or 0)
        mrec["mate_spans_locus"] = bool(spans)
        if spans:
            for ap in m.get_aligned_pairs():
                if ap[1] == POS0:
                    qp = ap[0]
                    mrec["mate_base"] = m.query_sequence[qp].upper() if (qp is not None and m.query_sequence) else None
                    mrec["mate_bq"] = int(m.query_qualities[qp]) if (qp is not None and m.query_qualities) else None
                    break
        out["mate"].append(mrec)
    return out

res = {"tumor": run(bam_access.open_tumor(), "tumor"), "normal": run(bam_access.open_normal(), "normal")}
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0206/extra_features.json", "w") as f:
    json.dump(res, f, indent=1, default=str)
print(json.dumps(res, indent=1, default=str))