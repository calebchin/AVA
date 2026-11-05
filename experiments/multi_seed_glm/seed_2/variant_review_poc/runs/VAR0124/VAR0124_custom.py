"""Custom view for VAR0124 chr8:73953148 T>A.

Extends the shared extractor's features with:
  - ref-read end-distance and NM distributions (to compare against alt reads)
  - strand-aware end distance (is the variant base near each read's end)
  - per-read detail: whether the alt base position is in the last 15-16bp window
  - ref-read base-quality at locus vs alt
"""
import sys, json, statistics, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor  # noqa: E402

CHROM, POS, REF, ALT = "chr8", 73953148, "T", "A"


def summarize(reads, label):
    nms, endds, bqs, mqs = [], [], [], []
    strands = collections.Counter()
    rows = []
    for r in reads:
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        # position of the variant base within the aligned read (0-based query index)
        roff = POS - 1 - r.reference_start
        qi = r.reference_start and None or None
        aligned = r.get_reference_positions()
        try:
            qi = aligned.index(POS - 1)
        except ValueError:
            continue
        seq = r.query_sequence
        if seq is None:
            continue
        base = seq[qi]
        q = r.query_qualities
        bq = int(q[qi]) if q is not None else None
        dist_to_right = len(seq) - qi - 1  # 3' end of raw read
        dist_to_left = qi
        endd = min(dist_to_left, dist_to_right)
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        mq = r.mapping_quality
        strands["-" if r.is_reverse else "+"] += 1
        nms.append(nm); endds.append(endd); bqs.append(bq); mqs.append(int(mq))
        rows.append(dict(base=str(base), strand="-" if r.is_reverse else "+", bq=bq,
                         mq=int(mq), nm=nm, end_dist=endd,
                         left=dist_to_left, right=dist_to_right,
                         start=r.reference_start, len=len(seq), name=r.query_name,
                         cig=r.cigarstring))
    summary = dict(
        label=label, useable=len([x for x in nms if x is not None]),
        strands=dict(strands),
        bq=dict(mean=round(statistics.mean(bqs), 2) if bqs else None,
                med=statistics.median(bqs) if bqs else None),
        mq=dict(mean=round(statistics.mean(mqs), 2) if mqs else None,
                med=statistics.median(mqs) if mqs else None),
        nm=dict(mean=round(statistics.mean(nms), 2) if nms and all(v is not None for v in nms) else None,
                med=statistics.median(nms) if nms and all(v is not None for v in nms) else None,
                max=max((v for v in nms if v is not None), default=None)),
        end_dist=dict(mean=round(statistics.mean(endds), 2) if endds else None,
                      med=statistics.median(endds) if endds else None,
                      max=max(endds, default=None), min=min(endds, default=None)),
    )
    return summary, rows


sam = open_tumor()
reads = list(sam.fetch(CHROM, POS - 120, POS + 120))
ref_reads, alt_reads, other = [], [], []
for r in reads:
    if r.is_unmapped or r.is_secondary or r.is_supplementary:
        continue
    aligned = r.get_reference_positions()
    try:
        qi = aligned.index(POS - 1)
    except ValueError:
        continue
    base = r.query_sequence[qi] if (r.query_sequence) else None
    if base is None:
        continue
    if r.query_sequence[qi] == ALT:
        alt_reads.append(r)
    elif r.query_sequence[qi] == REF:
        ref_reads.append(r)
    else:
        other.append(r)

s_ref, rows_ref = summarize(ref_reads, "tumor_ref")
s_alt, rows_alt = summarize(alt_reads, "tumor_alt")
out = dict(ref_summary=s_ref, alt_summary=s_alt,
           alt_rows=rows_alt, ref_tail_rows=rows_ref[:40],
           other_count=len(other))
print(json.dumps(out, indent=1)[:6000])
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0124/custom_view.json", "w") as f:
    json.dump(out, f, indent=1)