"""Extra context features for VAR0239 chr6:168587809 G>A (my modified extractor pass).

Adds vs the shared extractor:
  - +/-25bp window mismatch context: per-position mismatch counts in tumor+normal
    (is this locus inside a cluster of mismatches? any nearby indels?)
  - NM distribution of REF reads (baseline, so alt NM=1 can be interpreted)
  - full per-alt-read detail: CIGAR, mate position, pair flags, query position of
    the alt base, neighboring bases in the read
Read-only: uses bam_access; writes only to this run directory.
"""
import json
import os
import sys
import collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0239")

CHROM, POS, REF, ALT = "chr6", 168587809, "G", "A"
POS0 = POS - 1
WIN = 25
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0239/evidence.json"


def mismatches_per_position(sample, chrom, start0, end0):
    """pos0 -> [counts by base ACGT]; also indel events at pos0."""
    from bam_access import open_tumor, open_normal
    bam = open_tumor() if sample == "tumor" else open_normal()
    counts = collections.defaultdict(collections.Counter)
    indels = collections.defaultdict(collections.Counter)
    for col in bam.pileup(chrom, start0, end0, truncate=False, stepper="nofilter",
                          max_depth=10000, ignore_overlaps=False):
        refpos = col.reference_pos
        if not (start0 <= refpos < end0):
            continue
        for read in col.pileups:
            if read.is_del or read.is_refskip:
                indels[refpos]["del"] += 1
                continue
            q = read.alignment.query_sequence
            if q is None:
                continue
            qb = read.alignment.query_qualities
            base = q[read.query_position]
            counts[refpos][base] += 1
            if read.indel != 0:
                kind = "ins" if read.indel > 0 else "del"
                indels[refpos][kind] += abs(read.indel)
    bam.close()
    return counts, indels


def ref_read_nms_and_readpositions(sample):
    from bam_access import open_tumor, open_normal
    bam = open_tumor() if sample == "tumor" else open_normal()
    nms = []
    for read in bam.fetch(CHROM, POS0 - 120, POS0 + 120):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        if read.mapping_quality < 1:
            continue
        if read.reference_start <= POS0 < read.reference_end:
            nm = read.get_tag("NM") if read.has_tag("NM") else None
            nms.append(nm)
    bam.close()
    return collections.Counter(nms)


def alt_read_full_detail(sample):
    from bam_access import open_tumor, open_normal
    bam = open_tumor() if sample == "tumor" else open_normal()
    rows = []
    for read in bam.fetch(CHROM, POS0, POS0 + 1):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        if read.reference_start > POS0 or read.reference_end <= POS0:
            continue
        try:
            pairs = read.get_aligned_pairs(with_seq=True)
        except Exception:
            pairs = []
        qb = None
        for p in pairs:
            if p[1] == POS0:
                qb = p[0]
        seq = read.query_sequence
        bq = read.query_qualities
        ctx = None
        if qb is not None and 5 <= qb < len(seq) - 5:
            ctx = seq[qb - 5:qb + 6]
        rows.append({
            "qname": read.query_name,
            "cigar": read.cigarstring,
            "mapq": read.mapping_quality,
            "strand": "-" if read.is_reverse else "+",
            "altbase": seq[qb] if qb is not None else None,
            "bq": bq[qb] if qb is not None and bq is not None else None,
            "query_pos_of_base": qb,
            "read_len": len(seq) if seq else None,
            "dist_to_5p": (len(seq) - 1 - qb) if (qb is not None and read.is_reverse) else qb,
            "dist_to_3p": qb if (qb is not None and read.is_reverse) else (len(seq) - 1 - qb) if qb is not None else None,
            "seq_ctx": ctx,
            "nm": read.get_tag("NM") if read.has_tag("NM") else None,
            "duplicate": bool(read.is_duplicate),
            "proper_pair": bool(read.is_proper_pair),
            "mate_pos": read.next_reference_start,
            "mate_reverse": bool(read.mate_is_reverse),
            "start": read.reference_start,
            "mean_bq_of_read": round(sum(bq) / len(bq), 1) if bq else None,
        })
    bam.close()
    return rows


result = {
    "extra_note": "custom context pass; window +/-25bp around chr6:168587809",
    "tumor": {
        "ref_read_NM_distribution_out_of_250bp_window": dict(ref_read_nms_and_readpositions("tumor")),
        "alt_read_full_detail": alt_read_full_detail("tumor"),
    },
    "normal": {
        "ref_read_NM_distribution_out_of_250bp_window": dict(ref_read_nms_and_readpositions("normal")),
        "alt_read_full_detail": alt_read_full_detail("normal"),
    },
    "window": {},
}

for sample in ("tumor", "normal"):
    counts, indels = mismatches_per_position(sample, CHROM, POS0 - WIN, POS0 + WIN + 1)
    mism = {}
    for p in sorted(counts):
        c = counts[p]
        tot = sum(c.values())
        top = c.most_common(2)
        if top and top[0][0] != "N":
            nonmajor = tot - top[0][1]
        else:
            nonmajor = tot
        mism[str(p + 1)] = {"total": tot, "nonmajor": nonmajor,
                            "top": [(b, n) for b, n in top]}
    result["window"][sample] = {
        "positions_with_mismatches_gt2": {k: v for k, v in mism.items() if v["nonmajor"] > 2},
        "indel_events": {str(p): dict(c) for p, c in sorted(indels.items()) if c},
    }

with open(OUT + ".custom", "w") as fh:
    json.dump(result, fh, indent=2)
print(json.dumps({
    "tumor_ref_NM": result["tumor"]["ref_read_NM_distribution_out_of_250bp_window"],
    "normal_ref_NM": result["normal"]["ref_read_NM_distribution_out_of_250bp_window"],
    "tumor_alt_detail": result["tumor"]["alt_read_full_detail"],
    "normal_alt_detail": result["normal"]["alt_read_full_detail"],
    "tumor_win_hot": result["window"]["tumor"]["positions_with_mismatches_gt2"],
    "normal_win_hot": result["window"]["normal"]["positions_with_mismatches_gt2"],
    "tumor_indels": result["window"]["tumor"]["indel_events"],
    "normal_indels": result["window"]["normal"]["indel_events"],
}, indent=2))