"""Custom supplement for VAR0247 chr14:99883204 G>T.
Adds: ref-read NM baseline, alt-read full quality string context, mate info,
and pileup at flanking positions. Reads alignment files only via bam_access.
"""
import sys
import statistics
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr14", 99883204, "G", "T"
zero = POS - 1

def site_pileup(bam):
    ref_nm, alt_rec = [], []
    details = []
    for rec in bam.fetch(CHROM, zero - 1, zero + 1):
        if rec.is_duplicate or rec.is_secondary or rec.is_supplementary or rec.is_unmapped:
            continue
        seq = rec.query_sequence
        qual = rec.query_qualities
        qpos = rec.get_reference_positions(full_length=True)
        b = next((i for i, rp in enumerate(qpos) if rp == zero), None)
        if b is None:
            continue
        base = seq[b].upper()
        bq = qual[b]
        nm = rec.get_tag("NM") if rec.has_tag("NM") else None
        row = {
            "base": base,
            "bq": int(bq),
            "nm": nm,
            "strand": "-" if rec.is_reverse else "+",
            "mapq": rec.mapping_quality,
            "ref_start": rec.reference_start + 1,
            "end_dist_left": b,
            "end_dist_right": len(seq) - b - 1,
            "readlen": len(seq),
            "proper": rec.is_proper_pair,
            "mate_rev": rec.mate_is_reverse,
            "read1": rec.is_read1,
        }
        details.append(row)
        if base == REF and nm is not None:
            ref_nm.append(nm)
        elif base == ALT:
            alt_rec.append(row)
    return details, ref_nm, alt_rec

out = {}
for name, bam in (("tumor", open_tumor()), ("normal", open_normal())):
    details, ref_nm, alts = site_pileup(bam)
    other = [d for d in details if d["base"] not in (REF, ALT)]
    out[name] = {
        "n_primary_with_base": len(details),
        "ref_nm_median": statistics.median(ref_nm) if ref_nm else None,
        "ref_nm_mean": round(statistics.mean(ref_nm), 2) if ref_nm else None,
        "ref_nm_max": max(ref_nm) if ref_nm else None,
        "ref_nm_dist": {v: ref_nm.count(v) for v in sorted(set(ref_nm))},
        "other_base_count": len(other),
        "other_bases": [d["base"] for d in other],
        "alt_rows": alts,
        "alt_left_dists": [d["end_dist_left"] for d in alts],
        "alt_right_dists": [d["end_dist_right"] for d in alts],
        "alt_readlen": [d["readlen"] for d in alts],
        "alt_read1_flags": [d["read1"] for d in alts],
    }

# flanking context: bases at POS-2..POS+2 count of ref-matching
for name, bam in (("tumor", open_tumor()), ("normal", open_normal())):
    ctx = {}
    for off in (-2, -1, 0, 1, 2):
        p = zero + off
        if off == 0:
            continue
        counts = {}
        for rec in bam.fetch(CHROM, p, p + 1):
            if rec.is_duplicate or rec.is_secondary or rec.is_supplementary or rec.is_unmapped:
                continue
            qpos = rec.get_reference_positions(full_length=True)
            i = next((j for j, rp in enumerate(qpos) if rp == p), None)
            if i is None:
                continue
            b = rec.query_sequence[i].upper()
            counts[b] = counts.get(b, 0) + 1
        ctx[str(off)] = counts
    out[name]["flanking_context"] = ctx

import json
with open(__file__.rsplit("/", 1)[0] + "/VAR0247_extra.json", "w") as f:
    json.dump(out, f, indent=2)
print(json.dumps(out, indent=2))