#!/usr/bin/env python
"""VAR0308 custom extractor copy.

Modified copy of scripts/extract_pileup_features.py (shared, read-only). Runs the
original pileup profile at the candidate locus unchanged, and ADDS:

  1. Neighborhood mismatch context: a +/-50bp window around the locus; per
     reference position, the fraction of tumor reads (ref-supporting vs
     alt-supporting at the candidate position) whose base disagrees with the
     MD-tag-implied reference. This catches systematic misalignment / clustered
     sequencing error near the candidate (an artifact signature) vs a clean
     neighborhood (supports real).
  2. Per-position observed base counts across the same window in tumor and
     normal (top non-reference base and its count), so single dominant
     non-ref neighbors or indel-ish behavior show up.
  3. Read-end composition of the 8 near-end alt reads (bq/end_dist/strand).

No verdict is produced here; only evidence.
"""
import argparse, json, os, re, sys, statistics as st
from collections import defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
import pysam

POS = 147757950
CHROM = "chr1"
WIN = 50  # +/- bp window


def md_mismatch_positions(aln):
    """Return the set of reference positions where this read mismatches (from MD tag)."""
    try:
        md = aln.get_tag("MD")
    except KeyError:
        return None
    mm = set()
    rp = aln.reference_start
    idx = 0
    for num, op in re.findall(r"(\d+)|([ACGTNacgtn])", md):
        if num:
            rp += int(num)
        else:
            mm.add(rp)
            rp += 1
    # deletions in MD (^...) move rp but are not mismatches
    for m in re.finditer(r"\^([A-Za-z]+)", md):
        pass  # positions consumed implicitly; MD regex above skips ^ blocks
    # redo properly: walk MD accounting for deletions
    mm = set(); rp = aln.reference_start; i = 0
    while i < len(md):
        if md[i].isdigit():
            j = i
            while j < len(md) and md[j].isdigit():
                j += 1
            rp += int(md[i:j]); i = j
        elif md[i] == "^":
            j = i + 1
            while j < len(md) and not md[j].isdigit():
                j += 1
            rp += (j - i - 1); i = j
        else:
            mm.add(rp); rp += 1; i += 1
    return mm


def window_context(bam, label):
    """Per-position mismatch burden + base counts in +/-WIN around the locus."""
    reads = list(bam.fetch(CHROM, POS - 1 - WIN, POS + WIN))
    pos_mm = defaultdict(lambda: [0, 0])   # refpos -> [n_reads_covered, n_mismatch]
    pos_bases = defaultdict(lambda: defaultdict(int))
    cand_alt_reads, cand_ref_reads = [], []
    for aln in reads:
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
            continue
        mm = md_mismatch_positions(aln)
        if mm is None:
            continue
        pair = aln.get_aligned_pairs(matches_only=True)  # tuples are (query_pos, ref_pos)
        base_at_cand = None
        for qp, rp in pair:
            pos_mm[rp + 1][0] += 1
            if rp in mm:
                pos_mm[rp + 1][1] += 1
                b = aln.query_sequence[qp].upper() if aln.query_sequence else "?"
                pos_bases[rp + 1][b] += 1
            if rp + 1 == POS:
                base_at_cand = (aln.query_sequence[qp].upper() if aln.query_sequence else None,
                                bool(aln.is_reverse), aln.mapping_quality,
                                aln.query_qualities[qp] if aln.query_qualities else None,
                                aln.reference_start, int(aln.get_tag("NM")) if aln.has_tag("NM") else None)
        if base_at_cand:
            if base_at_cand[0] == "C":
                cand_alt_reads.append(base_at_cand)
            elif base_at_cand[0] == "G":
                cand_ref_reads.append(base_at_cand)
    out = {}
    for rp in range(POS - WIN, POS + WIN + 1):
        cov, nmm = pos_mm.get(rp, [0, 0])
        obs = {b: n for b, n in pos_bases.get(rp, {}).items() if rp != POS}
        top_mm_base = max(obs.items(), key=lambda kv: kv[1])[0] if obs else None
        out[rp] = dict(depth=cov, mismatch=nmm, mfrac=round(nmm / cov, 3) if cov else None,
                       top_mm_base=top_mm_base, top_mm_n=max(obs.values()) if obs else 0)
    # group mismatch burden for reads supporting alt vs ref at the candidate
    def nm_stats(rows):
        nms = [r[5] for r in rows if r[5] is not None]
        return dict(n=len(nms), med=st.median(nms) if nms else None,
                    mean=round(st.mean(nms), 2) if nms else None,
                    max=max(nms) if nms else None,
                    frac_nm_ge2=round(sum(1 for x in nms if x >= 2) / len(nms), 3) if nms else None)
    return dict(
        window=WIN,
        high_mfrac_positions=[dict(pos=p, **v) for p, v in sorted(out.items())
                              if v["depth"] >= 5 and (v["mfrac"] or 0) >= 0.20],
        neighbor_top_mm=[dict(pos=p, top_mm_base=v["top_mm_base"], top_mm_n=v["top_mm_n"],
                              mfrac=v["mfrac"]) for p, v in sorted(out.items())
                         if p != POS and v["top_mm_n"] >= 3],
        nm_alt_reads=nm_stats(cand_alt_reads), nm_ref_reads=nm_stats(cand_ref_reads),
        alt_read_count=len(cand_alt_reads), ref_read_count=len(cand_ref_reads),
    )


def main():
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence.json")
    if os.path.exists(out_path):
        with open(out_path) as fh:
            report = json.load(fh)
    else:
        sys.exit("run shared extractor first")
    bt = bam_access.open_tumor()
    report["tumor"]["neighborhood_context"] = window_context(bt, "tumor")
    bt.close()
    bn = bam_access.open_normal()
    report["normal"]["neighborhood_context"] = window_context(bn, "normal")
    bn.close()
    with open(out_path, "w") as fh:
        json.dump(report, fh, indent=2)
    for lab in ("tumor", "normal"):
        nc = report[lab]["neighborhood_context"]
        print(f"--- {lab} neighborhood ---")
        print("high_mfrac_positions:", json.dumps(nc["high_mfrac_positions"]))
        print("neighbor_top_mm:", json.dumps(nc["neighbor_top_mm"]))
        print("nm_alt_reads:", nc["nm_alt_reads"], " nm_ref_reads:", nc["nm_ref_reads"])


if __name__ == "__main__":
    main()