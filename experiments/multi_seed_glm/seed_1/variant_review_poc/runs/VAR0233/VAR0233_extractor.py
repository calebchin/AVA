"""Modified extractor for VAR0233 (chr6:146009652 A>C).
Derived from scripts/extract_pileup_features.py; adds:
  - local context window (-50..+50): other mismatching bases in tumor reads
    (to see if the alt is part of a misaligned/complex region)
  - per-alt-read zygosity-in-pair check via read-pair overlap (mate agreement
    where mates overlap the locus)
  - fragment-level grouping of alt reads (same-start pairs, mate coordinates)
Writes only to this run directory (supplementary_features.json).
"""
import json
import os
import sys
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS, REF, ALT = "chr6", 146009652, "A", "C"
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0233/supplementary_features.json"
POS0 = POS - 1  # 0-based

feat = {
    "variant_id": "VAR0233",
    "locus": f"{CHROM}:{POS}",
}


def pileup_for(path_open):
    f = path_open()
    per_read = []  # (qname, is_rev, mapq, dict pos->(base,bq))
    ref_base = None
    for p in f.pileup(CHROM, POS0, POS0 + 1, stepper="all", truncate=True,
                      min_base_quality=0, max_depth=100000):
        if p.reference_pos != POS0:
            continue
        ref_base = p.alignment_ref_sequence if hasattr(p, "alignment_ref_sequence") else None
        for pr in p.pileups:
            a = pr.alignment
            if a.is_unmapped or a.is_secondary or a.is_supplementary:
                continue
            if pr.is_del or pr.is_refskip:
                continue
            qpos = pr.query_position
            bq = a.query_qualities[qpos] if qpos is not None else 0
            base = a.query_sequence[qpos].upper()
            per_read.append((a.query_name, a.is_reverse, a.mapping_quality, base, bq))
    return f, per_read, ref_base


def context_mismatches(f, alt_flag_bases):
    """For reads overlapping the 101bp window, count mismatches away from the
    tumor-consensus per position, outside the variant base itself."""
    start, end = POS0 - 50, POS0 + 50
    counts = [Counter() for _ in range(start, end)]
    n_reads = 0
    for a in f.fetch(CHROM, start, end):
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_unmapped:
            continue
        if a.has_tag("SA"):
            continue
        seq = a.query_sequence
        qual = a.query_qualities
        if seq is None:
            continue
        n_reads += 1
        for bp, qp in a.get_aligned_pairs(matches_only=True):
            if bp < start or bp >= end:
                continue
            counts[bp - start][seq[qp].upper()] += 1
    # per-position consensus = majority base
    pos_alt_away = {}
    for i, c in enumerate(counts):
        if not c:
            continue
        cons, n = c.most_common(1)[0]
        other = sum(v for b, v in c.items() if b != cons)
        j = start + i
        if other and j != POS0:
            pos_alt_away[j + 1] = {"consensus": cons, "n_other": other,
                                   "counts": dict(c)}
    return n_reads, pos_alt_away


def main():
    tf = open_tumor()
    nf = open_normal()
    def alt_reads(fileobj):
        out = []
        for p in fileobj.pileup(CHROM, POS0, POS0 + 1, stepper="all",
                                truncate=True, min_base_quality=0, max_depth=100000):
            if p.reference_pos != POS0:
                continue
            for pr in p.pileups:
                a = pr.alignment
                if a.is_unmapped or a.is_secondary or a.is_supplementary or pr.is_del or pr.is_refskip:
                    continue
                qpos = pr.query_position
                if qpos is None:
                    continue
                base = a.query_sequence[qpos].upper()
                if base == ALT:
                    out.append(a)
        return out

    t_alt = alt_reads(tf)
    n_alt = alt_reads(nf)

    # mate agreement: for each alt read, if its mate also overlaps the locus,
    # does the mate read carry ALT there?
    mate_info = []
    for a in t_alt:
        mate = a.next_reference_start  # 0-based
        mrec = None
        if a.is_paired and not a.mate_is_unmapped and a.next_reference_name == CHROM:
            for m in tf.fetch(CHROM, POS0, POS0 + 1):
                if m.query_name == a.query_name and m.is_read1 != a.is_read1:
                    mrec = m
                    break
        entry = {
            "qname": a.query_name,
            "strand": "-" if a.is_reverse else "+",
            "mate_pos_1based": (a.next_reference_start + 1) if a.next_reference_start >= 0 else None,
            "mate_overlaps_locus": False,
            "mate_base": None,
            "mate_bq": None,
        }
        if mrec is not None and mrec.reference_start <= POS0 < mrec.reference_end:
            entry["mate_overlaps_locus"] = True
            for bp, qp in mrec.get_aligned_pairs(matches_only=True):
                if bp == POS0:
                    entry["mate_base"] = mrec.query_sequence[qp].upper()
                    entry["mate_bq"] = mrec.query_qualities[qp]
                    break
        mate_info.append(entry)

    overlapping_mates = [m for m in mate_info if m["mate_overlaps_locus"]]
    mate_agree = [m for m in overlapping_mates if m["mate_base"] == ALT]
    mate_disagree = [m for m in overlapping_mates if m["mate_base"] not in (None, ALT)]

    # independent molecule count: distinct fragments (qname base), and
    # distinct fragment starts
    frags = set(a.query_name for a in t_alt)
    starts = set((a.reference_start, a.is_reverse) for a in t_alt)

    # tumor context: mismatches away from consensus near the locus
    t_norm_reads, t_ctx = context_mismatches(tf, None)
    n_norm_reads, n_ctx = context_mismatches(nf, None)

    feat["tumor_alt_reads"] = len(t_alt)
    feat["tumor_alt_distinct_qnames"] = len(frags)
    feat["tumor_alt_distinct_start_strand_pairs"] = len(starts)
    feat["same_qname_count_occurrences"] = dict(Counter(a.query_name for a in t_alt))
    feat["mate_info"] = mate_info
    feat["mates_overlapping_locus"] = len(overlapping_mates)
    feat["mates_carrying_alt"] = len(mate_agree)
    feat["mates_not_carrying_alt"] = len(mate_disagree)
    feat["tumor_reads_in_context_window"] = t_norm_reads
    feat["normal_reads_in_context_window"] = n_norm_reads
    feat["tumor_context_mismatch_positions"] = t_ctx
    feat["normal_context_mismatch_positions"] = n_ctx
    feat["alt_read_positions_in_read"] = [
        sorted(a.get_aligned_pairs(matches_only=True)) and None for a in t_alt
    ]

    # distance of variant from read ends, computed directly
    ends = []
    for a in t_alt:
        for bp, qp in a.get_aligned_pairs(matches_only=True):
            if bp == POS0:
                ends.append((a.query_lengths[0] if hasattr(a, "query_lengths") else a.infer_query_length()) - qp)
    feat["raw_end_distances"] = ends

    with open(OUT, "w") as fh:
        json.dump(feat, fh, indent=2)
    print("wrote", OUT)
    print("tumor alt reads:", len(t_alt), "distinct qnames:", len(frags),
          "distinct start/strand:", len(starts))
    print("mates overlapping locus:", len(overlapping_mates),
          "carrying alt:", len(mate_agree), "not carrying:", len(mate_disagree))
    print("tumor context mismatch positions (other than locus):",
          len(t_ctx), "normal:", len(n_ctx))


def qp_base(a):
    return None


main()