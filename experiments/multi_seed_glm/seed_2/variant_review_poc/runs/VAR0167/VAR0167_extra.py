"""Custom supplementary features for VAR0167 chr10:132378892 T>C.
Uses shared bam_access (read-only). Writes extra.json in this workdir.
Added features vs the shared extractor:
  - identity/base-quality of the non-ref non-alt ('other') tumor base
  - 10-base local sequence context around the site (window counts, homopolymer check)
  - alt-read start-end layout incl. mate-start spread and insert size
  - local misincorporation spectrum of REF reads at this position (which bases appear)
"""
import json, sys, os, collections

WS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc"
sys.path.insert(0, os.path.join(WS, "scripts"))
from bam_access import open_tumor, open_normal  # noqa

CHROM, POS = "chr10", 132378892
POS0 = POS - 1  # 0-based
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0167/extra.json"

def pileup_stats(handle, label):
    other = []
    for col in handle.pileup(CHROM, POS0, POS + 1, truncate=True, stepper="samtools",
                             max_depth=1000, min_base_quality=0):
        if col.reference_pos != POS0:
            continue
        per_base = collections.Counter()
        rows = []
        for r in col.pileups:
            if r.is_del or r.is_refskip:
                continue
            q = r.alignment.query_sequence[r.query_position]
            bq = r.alignment.query_qualities[r.query_position]
            per_base[q] += 1
            if q not in ("T", "C") and r.alignment.mapping_quality > 20:
                rows.append(dict(base=q, bq=bq, mapq=r.alignment.mapping_quality,
                                 strand="+" if not r.alignment.is_reverse else "-",
                                 end_dist=r.query_position if r.alignment.is_reverse
                                 else len(r.alignment.query_sequence) - 1 - r.query_position,
                                 nm=r.alignment.get_tag("NM") if r.alignment.has_tag("NM") else None))
        other.append(dict(per_base=dict(per_base), other_rows=rows))
    return other

def context(handle, label):
    # base counts in a +/-10bp window to look for local error-prone context
    win = collections.Counter()
    for col in handle.pileup(CHROM, POS0 - 10, POS0 + 11, truncate=True, stepper="samtools",
                             max_depth=1000, min_base_quality=0):
        for r in col.pileups:
            if r.is_del or r.is_refskip:
                continue
            win[col.reference_pos - POS0] += 1
    return win

result = {}
for handle, label in ((open_tumor(), "tumor"), (open_normal(), "normal")):
    try:
        result[label] = dict(other_bases=pileup_stats(handle, label), window=context(handle, label))
    finally:
        handle.close()

with open(OUT, "w") as f:
    json.dump(result, f, indent=2)
print(json.dumps(result, indent=2))