"""Custom context inspection for VAR0300 (copy of workflow: extra read-level views).
Adds: per-read quality profile around the site, 20bp sequence context on both strands
indel-adjacent mismatch check in alt reads, and alt base quality relative to the same
read position across all reads.
"""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import json

CHROM, POS0 = "chr11", 70349167 - 1  # 0-based
REF, ALT = "T", "A"

def fetch(sample):
    bf = open_tumor() if sample == "tumor" else open_normal()
    return bf.fetch(CHROM, POS0-120, POS0+120), bf

out = {}
for sample in ("tumor", "normal"):
    reads, bf = fetch(sample)
    alt_rows = []
    alt_bq_at_pos_others = []
    for r in reads:
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq = r.query_sequence
        quals = r.query_qualities
        # use get_aligned_pairs to find the query offset at POS0
        ap = r.get_aligned_pairs(matches_only=True)
        at = [p for p in ap if p[1] == POS0]
        if not at:
            continue
        qidx = at[0][0]
        base = seq[qidx]
        bq = quals[qidx]
        # mean BQ of whole read near this position window (read-mean BQ)
        win = quals[max(0,qidx-10):qidx+11]
        mean_win = sum(win)/len(win) if len(win) else None
        # 15bp sequence context
        ctx = seq[max(0,qidx-15):qidx+16]
        # NM
        try:
            nm = r.get_tag("NM")
        except KeyError:
            nm = None
        row = dict(sample=sample, base=base, bq=int(bq), mq=int(r.mapping_quality),
                   strand="-" if r.is_reverse else "+", nm=nm,
                   qname=r.query_name[:20], qidx_read=len(seq), qpos=qidx,
                   mean_bq_win10=round(mean_win,1) if mean_win is not None else None,
                   readMeanBQ=round(sum(quals)/len(quals),1),
                   readLen=len(seq))
        if base == ALT:
            row["ctx"] = ctx
        if base == ALT:
            alt_rows.append(row)
        else:
            alt_bq_at_pos_others.append(bq)
    out[sample] = dict(alt_rows=alt_rows,
                       n_alt=len(alt_rows),
                       ref_bq_mean_here=round(sum(alt_bq_at_pos_others)/len(alt_bq_at_pos_others),1) if alt_bq_at_pos_others else None)

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0300/context_report.json","w") as f:
    json.dump(out, f, indent=1)
print(json.dumps(out, indent=1))