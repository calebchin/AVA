# Custom read-level checks for VAR0087 chr3:75808337 G>A
# - ref-read NM distribution (tumor) for comparison with alt NM
# - positions of all mismatches in alt reads vs a few ref reads (nearby cluster?)
# - strand-specific ref/alt counts, and alt evidence in normal read
import sys, os, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS, REF, ALT = "chr3", 75808337, "G", "A"
pos0 = POS - 1

def mismatch_positions(aln, refseq_fwd=None):
    """Return list of (ref_pos1, base) for read positions where base differs from ref."""
    out = []
    try:
        qseq = aln.query_sequence.upper()
        qual = aln.query_qualities
    except Exception:
        return out
    if qseq is None:
        return out
    for qpos, rpos in aln.get_aligned_pairs(matches_only=True):
        if rpos is None or qpos is None:
            continue
        b = qseq[qpos]
        if b != "G":  # vs reference G at this locus only; other bases compare via full ref
            pass
        out.append((rpos, b, (qual[qpos] if qual is not None else None)))
    return out

def main():
    for name, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
        bam = opener()
        # fetch reads overlapping the locus
        reads = list(bam.fetch(CHROM, pos0, pos0 + 1))
        prim = [a for a in reads if not (a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail)]
        # determine reference base context from reads themselves: consensus at locus
        ref_nms, alt_nms = [], []
        alt_reads, ref_reads = [], []
        for a in prim:
            if a.query_sequence is None:
                continue
            pairs = a.get_aligned_pairs(matches_only=True)
            b = q = None
            for qp, rp in pairs:
                if rp == pos0:
                    b = a.query_sequence[qp].upper()
                    q = qp
                    break
            if b is None:
                continue
            nm = a.get_tag("NM") if a.has_tag("NM") else -1
            if b == REF:
                ref_nms.append(nm)
                ref_reads.append((a, q))
            elif b == ALT:
                alt_nms.append(nm)
                alt_reads.append((a, q))
        print(f"== {name} ==")
        if ref_nms:
            print("ref NM: median", st.median(ref_nms), "min", min(ref_nms), "max", max(ref_nms), "n", len(ref_nms),
                  "mean", round(st.mean(ref_nms), 2))
        print("alt NM:", alt_nms)
        # where do mismatches sit in alt reads (relative to the locus)? count mismatches within +/- 50bp
        locus = pos0
        for a, q in alt_reads:
            pairs = a.get_aligned_pairs(matches_only=True)
            qseq = a.query_sequence.upper()
            qual = a.query_qualities
            mm = []
            for qp, rp in pairs:
                if rp is None or qp is None:
                    continue
                if rp < pos0 - 100 or rp > pos0 + 100:
                    continue
                if qseq[qp] != REF and rp != pos0:
                    mm.append((rp - POS, qseq[qp], qual[qp] if qual else None, a.mapping_quality, a.is_reverse))
            mmothers = [m for m in mm if m[0] != 0]
            same_pos_count = 0
            print(f"read start={a.reference_start+1} rev={a.is_reverse} MQ={a.mapping_quality} locus base qpos={q} "
                  f"errors_within_100bp={len(mmothers)} offsets={[m[0] for m in mmothers]}")
        bam.close()

main()