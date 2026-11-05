"""Supplementary view VAR0308 chr1:147757950 G>C.

Based on scripts/extract_pileup_features.py (shared, read-only). Changes vs the
shared script:
  - additionally profiles REF reads (NM, BQ, end-distance) not just alt reads
  - profiles the +/-10bp neighborhood: per-read mismatch count windowed around
    the locus, to detect a locally noisy alignment region (misalignment artifact)
  - checks fragment structure of alt reads (mate overlaps: same start & both alt)
"""
import sys, json, statistics
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr1", 147757950, "G", "C"
POS0 = POS - 1
FLANK = 10

def profile(bam, name):
    reads = [r for r in bam.fetch(CHROM, POS0, POS0 + 1)]
    out = {}
    rows = []
    mismatches_window = []          # per primary read: #mismatched bases within +/-FLANK
    for r in reads:
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            rows.append(("nonprimary", None, None, None, None))
            continue
        if r.is_duplicate or r.is_qcfail:
            continue
        # alignment columns overlapping the window
        pos_mism, pos_bases = 0, 0
        pos1 = r.reference_start + 1
        for qp, rp in r.get_aligned_pairs(matches_only=False):
            if rp is None or qp is None:
                continue
            if rp and POS0 <= rp < POS0 + 1:
                pass
            if POS0 - FLANK <= rp < POS0 + 1 + FLANK:
                pos_bases += 1
                seq = r.query_sequence
                qual = r.query_qualities
                if seq[qp] != "N":
                    # count mismatch within window excluding the variant column itself
                    if rp != POS0 and r.query_sequence[qp] != r.query_sequence[qp]:  # placeholder
                        pass
        # simpler: recompute with query_alignment_sequence via get_aligned_pairs w/ seq
        out_row = {"strand": "-" if r.is_reverse else "+",
                   "bq": None, "mapq": r.mapping_quality,
                   "start": r.reference_start + 1, "end": r.reference_end,
                   "len": r.query_alignment_length, "nm": r.get_tag("NM") if r.has_tag("NM") else None}
        mismatches_window.append((pos_mism, pos_bases))
        rows.append(out_row)
    # second pass: precise per-column calls in the window
    win = {p: {"A": 0, "C": 0, "G": 0, "T": 0, "N": 0, "-": 0} for p in range(POS0 - FLANK, POS0 + 1 + FLANK)}
    var_col = {"A": 0, "C": 0, "G": 0, "T": 0, "-": 0}
    read_window_mism = {}
    for p in win:
        win[p] = {"A": 0, "C": 0, "G": 0, "T": 0, "-": 0}
    for col in bam.pileup(CHROM, POS0 - FLANK, POS0 + 1 + FLANK, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=True):
        p = col.reference_pos
        if p not in win:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            if pr.is_del or pr.is_refskip:
                win[p]["-"] += 1
                continue
            b = aln.query_sequence[pr.query_position]
            bq = aln.query_qualities[pr.query_position]
            if bq >= 20:
                win[p][b] += 1
            # per-read mismatch count inside window (exclude variant column itself)
            if p != POS0 and b != "G" and bq >= 20:
                key = (aln.query_name, "-" if aln.is_reverse else "+", aln.reference_start + 1)
                read_window_mism[key] = read_window_mism.get(key, 0) + 1
    # classify reads by their variant base (high-BQ only for the "clean" call)
    ref_reads, alt_reads = [], []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.is_del or pr.is_refskip:
                continue
            qp = pr.query_position
            b = aln.query_sequence[qp]
            bq = aln.query_qualities[qp]
            rec = {"strand": "-" if aln.is_reverse else "+", "bq": bq,
                   "mapq": aln.mapping_quality, "nm": aln.get_tag("NM") if aln.has_tag("NM") else None,
                   "start": aln.reference_start + 1, "end": aln.reference_end,
                   "alen": aln.query_alignment_length}
            dist = min(POS0 - aln.reference_start, (aln.reference_end - 1 - POS0))
            rec["end_dist"] = max(dist, 0)
            if b == ALT:
                alt_reads.append(rec)
            elif b == REF:
                ref_reads.append(rec)
    def nm_dist(rr):
        d = {}
        for x in rr:
            d[x["nm"]] = d.get(x["nm"], 0) + 1
        return d
    alt_frags = {}
    for x in alt_reads:
        alt_frags.setdefault((x["strand"], x["start"]), []).append(x)
    mate_overlap_alts = sum(1 for v in alt_frags.values() if len(v) >= 2)
    out = {
        "depth": len(ref_reads) + len(alt_reads),
        "ref_n": len(ref_reads), "alt_n": len(alt_reads),
        "ref_nm_dist": nm_dist(ref_reads),
        "alt_nm_dist": nm_dist(alt_reads),
        "ref_bq_median": statistics.median([x["bq"] for x in ref_reads]) if ref_reads else None,
        "alt_bq_median": statistics.median([x["bq"] for x in alt_reads]) if alt_reads else None,
        "alt_end_dist_median": statistics.median([x["end_dist"] for x in alt_reads]) if alt_reads else None,
        "alt_frag_n": len(alt_frags),
        "alt_frags_with_2_reads(mate_overlap)": mate_overlap_alts,
        "readlen_median": statistics.median([x["alen"] for x in alt_reads]) if alt_reads else None,
        "window_nonref_reads_gt0_mism": sum(1 for v in read_window_mism.values() if v > 0),
        "window_nonref_reads_total": len(read_window_mism),
        "window_mism_max": max(read_window_mism.values(), default=0),
    }
    print(f"== {name} ==")
    print(json.dumps(out, indent=1))
    print("  neighborhood columns (POS, A,C,G,T,-) :")
    for p in sorted(win):
        w = win[p]
        nonref = w["A"] + w["C"] + w["T"]
        if p == POS0 - 1 or p == POS0 or p == POS0 + 1:
            tag = " <-- variant" if p == POS0 else " (flank)"
        else:
            tag = ""
        print(f"   {p+1:>11}{tag:<12} A={w['A']:>2} C={w['C']:>2} G={w['G']:>2} T={w['T']:>2} del={w['-']:>2}")

bt = open_tumor(); profile(bt, "TUMOR"); bt.close()
bn = open_normal(); profile(bn, "NORMAL"); bn.close()