"""Custom derived features for VAR0132 chr15:57397684 C>T.

Compared to the shared extractor, this adds: NM/burden of REF reads at the
site (to contextualize alt NM=1), alt fragment-size / mate view, and ref-read
NM distribution. Uses the shared read-only helper for the BAM handles.
"""
import sys, os, statistics

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr15", 57397684, "C", "T"

out = {}

for sample, handle in (("tumor", open_tumor()), ("normal", open_normal())):
    ref_nm, ref_bq_at_site = [], []
    alt_frag_info = []
    for read in handle.fetch(CHROM, POS - 1, POS):
        if read.mapping_quality == 0 or read.is_duplicate or read.is_secondary or read.is_supplementary:
            continue
        pos0 = POS - 1
        seq = read.query_sequence
        qual = read.query_qualities
        # find read offset of the site
        off = None
        rp = read.reference_start
        for qpos, rpos in read.get_aligned_pairs(matches_only=True):
            if rpos == pos0:
                off = qpos
                break
        if off is None:
            continue
        base = seq[off]
        nm = read.get_tag("NM") if read.has_tag("NM") else None
        if base == REF:
            ref_nm.append(nm)
            ref_bq_at_site.append(int(qual[off]))
        elif base == ALT:
            d = read.query_length - off if not read.is_reverse else off + 1
            alt_frag_info.append({
                "nm": nm, "bq": int(qual[off]),
                "end_dist": d if d <= read.query_length / 2 else read.query_length + 1 - d,
                "read_len": read.query_length,
                "insert_size": read.template_length,
                "mate_pos": read.next_reference_start,
                "start": read.reference_start,
            })
    out[sample] = {
        "ref_nm_distribution": {str(k): ref_nm.count(k) for k in sorted(set(ref_nm))},
        "ref_nm_median": statistics.median(ref_nm) if ref_nm else None,
        "ref_bq_at_site_median": statistics.median(ref_bq_at_site) if ref_bq_at_site else None,
        "alt_detail": alt_frag_info,
    }
    handle.close()

import json
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "VAR0132_extra_features.json"), "w") as f:
    json.dump(out, f, indent=2)
print(json.dumps(out, indent=2))