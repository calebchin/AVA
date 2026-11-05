#!/usr/bin/env python3
# Extra read-level features for VAR0036 chr3:67167174 C>A, computed on top of the shared extractor.
# Uses only the shared read-only bam_access helper; writes to this workdir only.
import sys, json, statistics, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS, REF, ALT = "chr3", 67167174, "C", "A"
P0 = POS - 1  # 0-based

def cycle_pos(aln, refpos):
    # fractional position of refpos within the aligned span of the read
    return (refpos - aln.reference_start) / max(1, aln.reference_length)

out = {}
for name, openf in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bf = openf()
    reads = [r for r in bf.fetch(CHROM, P0, P0 + 1) if not (r.is_unmapped or r.is_secondary or r.is_supplementary)]
    recs = []
    for r in reads:
        seq = r.query_sequence
        qual = r.query_qualities
        b = pysam.FastqProxy  # noqa
        # find query offset for POS using aligned pairs
        qpos = None
        for qp, rp in r.get_aligned_pairs(matches_only=False):
            if rp == P0 and qp is not None:
                qpos = qp
                break
        if qpos is None:
            b_ = None; q_ = None; cyc = None
        else:
            b_ = seq[qpos]
            q_ = int(qual[qpos]) if qual is not None else None
            left = qpos; right = len(seq) - 1 - qpos
            cyc = round(min(left, right) / max(1, min(left, right)) if False else qpos / max(1, len(seq)), 3)
        recs.append({
            "base": b_, "bq": q_, "strand": "-" if r.is_reverse else "+",
            "nm": int(r.get_tag("NM")) if r.has_tag("NM") else None,
            "qstart": r.reference_start, "cycle_frac": cyc,
            "dup": r.is_duplicate,
            "aln_len": r.reference_length,
            "left_clip": r.cigartuples[0][1] if r.cigartuples and r.cigartuples[0][0] == 4 else 0,
        })
    depths = len(recs)
    ref_recs = [x for x in recs if x["base"] == REF]
    alt_recs = [x for x in recs if x["base"] == ALT]
    other = [x for x in recs if x["base"] not in (REF, ALT, None)]
    ref_nm = [x["nm"] for x in ref_recs if x["nm"] is not None]
    # neighborhood context: count non-ref/no-C>A-like mismatches overlapping +/- 1bp for alt reads
    nbr = []
    for r in reads:
        if r.is_unmapped:
            continue
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if P0 - 2 <= rp <= P0 + 2:
                i = qp
                nbr.append((rp - P0, r.query_sequence[i], int(r.query_qualities[i]) if r.query_qualities else None, r.is_reverse))
    out[name] = {
        "primary_reads": depths,
        "ref_count": len(ref_recs),
        "alt_count": len(alt_recs),
        "other": len(other),
        "ref_nm": {"n": len(ref_nm), "mean": round(statistics.mean(ref_nm), 2) if ref_nm else None,
                   "median": statistics.median(ref_nm) if ref_nm else None,
                   "max": max(ref_nm) if ref_nm else None},
        "alt_detail": alt_recs,
        "alt_dup": sum(1 for x in alt_recs if x["dup"]),
        "plus1bp_altlike": sum(1 for x in other if x["base"] == ALT),
        "window_mism": sorted(nbr, key=lambda t: t[0]),
    }
    bf.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0036/extra_features.json", "w") as f:
    json.dump(out, f, indent=2)
print(json.dumps(out, indent=2)[:6000])