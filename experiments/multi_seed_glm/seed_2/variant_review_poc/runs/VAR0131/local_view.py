import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import statistics

POS = 128607928  # 0-based
CHROM = "chr10"

out = {}
for label, fh in (("tumor", open_tumor()), ("normal", open_normal())):
    fwd_ref = rev_ref = fwd_alt = rev_alt = 0
    alt_rows = []
    ref_bq_tail = []
    for read in fh.fetch(CHROM, POS, POS + 1):
        if read.is_duplicate or read.is_secondary or read.is_supplementary or read.is_unmapped:
            continue
        seq = read.query_sequence
        qual = read.query_qualities
        refpos = read.get_reference_positions()
        if POS not in refpos:
            continue
        idx = refpos.index(POS)
        if idx >= len(seq) or idx >= len(qual):
            continue
        base = seq[idx].upper()
        bq = qual[idx]
        strand = "-" if read.is_reverse else "+"
        if base == "T":
            alt_rows.append({
                "strand": strand, "bq": bq,
                "q_start": int(qual[max(0, idx-8):idx+1][0]) if idx >= 8 else None,
                "bq_window_before": [int(q) for q in qual[max(0, idx-8):idx]],
                "bq_window_after": [int(q) for q in qual[idx+1:idx+9]],
                "read_len": len(qual),
                "idx_in_read": idx,
                "end_dist": min(idx, len(qual) - 1 - idx),
                "read_bq_median": float(statistics.median(qual)),
                "mapq": read.mapping_quality,
            })
            if strand == "+": fwd_alt += 1
            else: rev_alt += 1
        elif base == "C":
            if strand == "+": fwd_ref += 1
            else: rev_ref += 1
            if bq >= 35:
                ref_bq_tail.append(
                    (float(statistics.mean([int(q) for q in qual[max(0, idx-8):idx+1]])),
                     float(statistics.mean([int(q) for q in qual[idx:idx+9]]))))
    out[label] = {
        "ref_fwd": fwd_ref, "ref_rev": rev_ref, "alt_fwd": fwd_alt, "alt_rev": rev_alt,
        "alt_rows": alt_rows,
        "ref_local_bq_mean_8before": round(statistics.mean([x[0] for x in ref_bq_tail]), 2) if ref_bq_tail else None,
        "n_ref_bq_calc": len(ref_bq_tail),
    }

import json
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0131/local_view.json", "w") as f:
    json.dump(out, f, indent=2)
print(json.dumps(out, indent=2))
