#!/usr/bin/env python
"""Extra read-level features for VAR0229 beyond the shared extractor:
- ref-read NM distribution in tumor (baseline mismatch burden)
- mate-overlap handling: reads overlapping the locus from both mates (with ignore_overlaps=True)
- local context: base composition in +/-10bp around the locus in tumor and normal
- alt-read mate flag sanity (proper pairs, insert sizes)
"""
import json, sys, os
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
import pysam
from collections import Counter

CHROM, POS0, REF, ALT = "chr3", 97064756 - 1, "T", "A"

def pileup_one(bam, min_bq=0):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=min_bq, ignore_overlaps=True):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln, q = pr.alignment, pr.query_position
            if q is None or aln.query_sequence is None:
                continue
            out.append(dict(base=aln.query_sequence[q].upper(),
                            bq=int(aln.query_qualities[q]) if aln.query_qualities else None,
                            mapq=int(aln.mapping_quality), rev=bool(aln.is_reverse),
                            nm=(int(aln.get_tag("NM")) if aln.has_tag("NM") else None),
                            name=aln.query_name, start=aln.reference_start,
                            mate_same=bool(aln.mate_is_reverse == aln.is_reverse)))
    return out

def window_bases(bam, chrom, start0, end0):
    c = Counter()
    for col in bam.pileup(chrom, start0, end0, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            a, q = pr.alignment, pr.query_position
            if q is not None and a.query_sequence is not None:
                c[(col.reference_pos, a.query_sequence[q].upper())] += 1
    return c

res = {}
for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    rows = pileup_one(bam)
    alt = [r for r in rows if r["base"] == ALT]
    ref = [r for r in rows if r["base"] == REF]
    res[label] = {
        "n_rows": len(rows),
        "ref_nm": dict(Counter(r["nm"] for r in ref)),
        "alt_nm": dict(Counter(r["nm"] for r in alt)),
        "alt_reads": alt,
        "ref_bq_min": min((r["bq"] for r in ref if r["bq"] is not None), default=None),
    }
    # local context +/-10bp: how does the tumor pileup look at neighboring bases?
    c = window_bases(bam, CHROM, POS0 - 10, POS0 + 11)
    ctx = {}
    for p in range(POS0 - 10, POS0 + 11):
        counts = {b: c.get((p, b), 0) for b in "ACGTN"}
        tot = sum(counts.values())
        nonref = {b: n for b, n in counts.items() if n and not (p == POS0 and b == REF)}
        ctx[str(p + 1)] = {"total": tot, **nonref} if tot else None
    res[label]["context_plusminus10"] = ctx

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0229/extra_features.json", "w") as f:
    json.dump(res, f, indent=2)

# console summary
for label in ("tumor", "normal"):
    r = res[label]
    print(f"== {label}: rows={r['n_rows']} refNM={r['ref_nm']} altNM={r['alt_nm']} refBQmin={r['ref_bq_min']}")
    for a in r["alt_reads"]:
        print(f"   alt read {a['name']} start={a['start']} rev={a['rev']} mapq={a['mapq']} bq={a['bq']} nm={a['nm']} mate_same_strand={a['mate_same']}")
other = [x for x in res["tumor"]] # unused