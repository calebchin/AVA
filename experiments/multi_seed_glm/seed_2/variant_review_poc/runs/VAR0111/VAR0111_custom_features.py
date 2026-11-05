"""Custom read-level deep-dive for VAR0111 chr1:28190250 G>A.

Changes vs the shared extractor (all additive, read-level only, no labels):
  1. Fragment/mate reconciliation: for each alt read, find its mate and record
     whether the mate supports REF, ALT or other at the locus (mate-confirmed
     alt support vs single-read-only support within a fragment).
  2. Neighborhood mismatch context: per-read mismatch profile within +/-30 bp
     of the locus for ref and alt reads (which positions mismatch, to which
     base) to see whether alt reads carry extra error burden nearby.
  3. Read-position clustering of the alt base: exact distance to both ends,
     and whether alt reads' end distances cluster into a narrow band.
  4. Local base composition / context: observed reference base context around
     the locus from read alignment (sequence context +-6 bp via pileup seq),
     to spot homopolymer/low-complexity slippage contexts.
  5. Per-read alt support summarized by distinct fragment (qname).
"""
import json
import os
import sys
import statistics as st
from collections import Counter, defaultdict

import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr1", 28190250, "G", "A"
POS0 = POS1 - 1
WIN = 30  # +/- window around locus for mismatch context
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence.json")


def read_mismatches(aln, pos0):
    """All mismatches vs reference for the aligned block (query pos at locus window)."""
    out = []
    ref = aln.get_reference_sequence()
    for qpos, rpos, b in aln.get_aligned_pairs(matches_only=True):
        if rpos is None or qpos is None:
            continue
        if abs(rpos - pos0) > WIN:
            continue
        rb = ref[rpos].upper() if rpos < len(ref) else "N"
        qb = b.upper()
        if qb != rb:
            out.append({"read_pos_rel": qpos - [p for p, q, _ in aln.get_aligned_pairs(matches_only=True)][0],
                        "ref_pos": rpos + 1, "ref": rb, "alt_read_base": qb})
        # relative to locus
    return out


def analyze(sample):
    if sample == "tumor":
        bam = bam_access.open_tumor()
    else:
        bam = bam_access.open_normal()

    fetch_start = POS0 - WIN
    fetch_end = POS0 + WIN + 1
    reads = [r for r in bam.fetch(CHROM, fetch_start, fetch_end)
             if not r.is_unmapped and not r.is_secondary and not r.is_supplementary and not r.is_duplicate]

    site_info = {}
    per_read = []
    frag_map = defaultdict(dict)  # qname -> {'read1': base, 'read2': base}
    for r in reads:
        seq = r.query_sequence
        qual = r.query_qualities
        # resolve base at locus from aligned pairs
        base = None
        bq = None
        rel_start = None
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rel_start is None:
                rel_start = qp
            if rp == POS0:
                base = seq[qp].upper() if qp < len(seq) else None
                bq = int(qual[qp]) if qual is not None and qp < len(qual) else None
                rel_to_locus = qp - rel_start
        if base is None:
            continue  # deletion/skip at locus
        # distances to read ends (in aligned-bases sense)
        qend_dist = len(seq) - 1 - (max(qp for qp, rp in r.get_aligned_pairs(matches_only=True)))
        mism = []
        try:
            rseq = r.get_reference_sequence()
        except Exception:
            rseq = None
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp is None:
                continue
            if abs(rp - POS0) > WIN:
                continue
            rb = None
            if rseq and rp < len(rseq):
                rb = rseq[rp].upper()
            if rb is None:
                continue
            qb = seq[qp].upper()
            if qb != rb:
                mism.append((rp + 1, qb, int(qual[qp]) if qual is not None else None))
        try:
            rseq = r.get_reference_sequence()
        except Exception:
            rseq = None
        rec = {
            "qname": r.query_name,
            "has_md_ref_seq": rseq is not None and len(rseq) > 0,
            "is_read1": r.is_read1,
            "strand": "+" if not r.is_reverse else "-",
            "base": base,
            "bq": bq,
            "mapq": r.mapping_quality,
            "dist_to_start_aln_bp": POS0 - r.reference_start,
            "dist_to_end_aln_bp": r.reference_end - 1 - POS0,
            "softclip_l": r.query_alignment_start,
            "softclip_r": len(seq) - r.query_alignment_end,
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "mismatches_in_30bp": [(p + POS1 - POS0 if False else p, b) for (p, b, _) in mism],
            "nonlocus_mm_count": len([m for m in mism if m[0] != POS1]),
        }
        per_read.append(rec)
        frag_map[r.query_name][("r1" if r.is_read1 else "r2")] = base

    alt_recs = [x for x in per_read if x["base"] == ALT]
    ref_recs = [x for x in per_read if x["base"] == REF]
    n_alt = len(alt_recs)
    n_ref = len(ref_recs)

    # fragment-level mate support
    frag_support = []
    for qname, mates in frag_map.items():
        if ALT in mates.values():
            mate_bases = sorted(mates.values())
            frag_support.append({"qname": qname, "mates": mate_bases,
                                 "both_mates_alt": len(mates) == 2 and mates["r1"] == ALT and mates["r2"] == ALT})
    n_frags_alt = len(frag_support)
    n_frags_both_mates_alt = sum(1 for f in frag_support if f["both_mates_alt"])

    # neighborhood context: which bases appear around locus among REF reads (sequence context)
    # get reference bases around locus from ref reads' sequences
    win_seqs = []
    for r in reads[:400]:
        s, e = max(r.reference_start, POS0 - 6), min(r.reference_end, POS0 + 7)
        idxs = {rp: qp for qp, rp in r.get_aligned_pairs(matches_only=True)}
        contig = []
        for rp in range(s, e):
            if rp in idxs:
                contig.append(r.query_sequence[idxs[rp]].upper())
            else:
                contig.append("-")
        win_seqs.append("".join(contig))
    ctx = Counter(win_seqs) if win_seqs else {}

    # alt-read mismatch positions histogram across ALL reads (global noise level)
    locus_mm_hist = Counter()
    for r in reads:
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp is None:
                continue
            if rp == POS0:
                continue
            if abs(rp - POS0) > WIN:
                continue
            rb = None
            qb = r.query_sequence[qp].upper()
            try:
                rs2 = r.get_reference_sequence()
                if rp < len(rs2):
                    rb = rs2[rp].upper()
            except Exception:
                pass
            if rb is None:
                continue
            if qb != rb:
                locus_mm_hist[rp + 1 - POS1] += 1  # relative pos to locus

    summary = {
        "sample": sample,
        "reads_at_locus": len(per_read),
        "ref": n_ref,
        "alt": n_alt,
        "vaf": (n_alt / (n_alt + n_ref)) if (n_alt + n_ref) else None,
        "alt_frag_support": frag_support,
        "n_distinct_frags_alt": n_frags_alt,
        "n_frags_both_mates_alt": n_frags_both_mates_alt,
        "alt_end_dist_start": [x["dist_to_start_aln_bp"] for x in alt_recs],
        "alt_end_dist_end": [x["dist_to_end_aln_bp"] for x in alt_recs],
        "alt_mapq": [x["mapq"] for x in alt_recs],
        "alt_bq": [x["bq"] for x in alt_recs],
        "alt_strand": [x["strand"] for x in alt_recs],
        "alt_nonlocus_mm_counts": [x["nonlocus_mm_count"] for x in alt_recs],
        "alt_softclip": [(x["softclip_l"], x["softclip_r"]) for x in alt_recs],
        "ref_nonlocus_mm_median": st.median([x["nonlocus_mm_count"] for x in ref_recs]) if ref_recs else None,
        "ref_nonlocus_mm_mean": round(st.mean([x["nonlocus_mm_count"] for x in ref_recs]), 3) if ref_recs else None,
        "locus_window_mm_hist_top": locus_mm_hist.most_common(12),
        "context_top_seqs": ctx.most_common(6),
        "alt_read_rows": alt_recs,
    }
    bam.close()
    return summary


def main():
    res = {"variant_id": "VAR0111", "locus": f"{CHROM}:{POS1}", "change": f"{REF}>{ALT}",
           "custom_features": {}}
    for s in ("tumor", "normal"):
        res["custom_features"][s] = analyze(s)
    # merge into existing evidence.json
    with open(OUT) as f:
        ev = json.load(f)
    ev["custom_deep_dive"] = res["custom_features"]
    with open(OUT, "w") as f:
        json.dump(ev, f, indent=2, default=str)
    print(json.dumps(res, indent=1, default=str))


if __name__ == "__main__":
    main()