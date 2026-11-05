"""Custom read-level context check for VAR0002 chr11:132583025 G>A.

Derives, from the alignments only (no external resources):
  - local reference sequence reconstructed from MD tags of well-behaved reads
  - the full mismatch profile (read vs local ref) of every tumor read overlapping
    the locus, with emphasis on the 3 alt-supporting reads
  - mate positions/strand of the alt reads
  - per-position alt/mismatch counts in a +/-10 bp window (neighbor-mismatch clutter)
"""
import sys, os, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS0 = "chr11", 132583024  # 0-based
FLANK = 60
ALT_READ_QNAMES = set()

def md_ref_base(md_tag, ref_skip_seq):
    return None  # unused; reference built from reads below

def build_local_ref(reads, span_lo, span_hi):
    """Reconstruct reference by consensus of reads with MD tag; MD gives mismatches vs ref."""
    # simplest robust approach: majority of high-BQ bases per column among PRIMARY reads without INDEL spanning
    counts = [collections.Counter() for _ in range(span_hi - span_lo)]
    for r in reads:
        if r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if span_lo <= rp < span_hi:
                q = r.query_qualities[qp]
                if q >= 30:
                    counts[rp - span_lo][r.query_sequence[qp]] += 1
    ref = []
    amb = []
    for c in counts:
        if not c:
            ref.append("N"); amb.append(True)
        else:
            b, n = c.most_common(1)[0]
            tot = sum(c.values())
            ref.append(b if tot >= 5 and n / tot >= 0.85 else "N")
            amb.append(not (tot >= 5 and n / tot >= 0.85))
    return "".join(ref), amb

def main():
    span_lo, span_hi = POS0 - FLANK, POS0 + FLANK + 1
    out = {}
    for sample, opener in (("tumor", open_tumor), ("normal", open_normal)):
        bam = opener()
        reads = [r for r in bam.fetch(CHROM, POS0 - 5, POS0 + 6)]
        reads = [r for r in reads if not (r.is_secondary or r.is_supplementary)]
        refseq, amb = build_local_ref(reads, span_lo, span_hi)
        ref_base = refseq[POS0 - span_lo]
        readinfo = []
        for r in reads:
            seq, qual = r.query_sequence, r.query_qualities
            # aligned pairs, find base at locus + all vs-ref mismatches with BQ>=25
            mism = []
            base_at_locus = None
            bq_at_locus = None
            for qp, rp in r.get_aligned_pairs(matches_only=True):
                if rp == POS0:
                    base_at_locus = seq[qp]
                    bq_at_locus = qual[qp]
                if rp is not None and span_lo <= rp < span_hi and rp != POS0:
                    if amb[rp - span_lo]:
                        continue
                    rb = refseq[rp - span_lo]
                    if rb != "N" and seq[qp] != rb and qual[qp] >= 25:
                        mism.append((rp + 1, seq[qp], rb, qual[qp]))
            readinfo.append({
                "qname": r.query_name,
                "flag": r.flag,
                "strand": "-" if r.is_reverse else "+",
                "mapq": r.mapping_quality,
                "start": r.reference_start + 1,
                "mate_ref": (r.next_reference_start + 1 if r.next_reference_id >= 0 else None),
                "mate_same_region": bool(r.next_reference_id >= 0 and r.next_reference_id == r.reference_id
                                         and abs((r.next_reference_start or 0) - POS0) < 2000),
                "ins_len": sum(len(x[1]) for x in r.get_aligned_pairs() if x[1] is not None and x[0] is None),
                "del_len": sum(len(r.get_cigar_stats()[1][i] if False else []) for i in []),  # skip
                "del_events": sum(1 for op, ln in r.cigartuples if op == 2),
                "softclip": sum(ln for op, ln in (r.cigartuples or []) if op == 4),
                "num_mismatches_bq25": len(mism),
                "locus_base": base_at_locus,
                "locus_bq": bq_at_locus,
                "mismatches": mism,
            })
        alt_reads = [x for x in readinfo if x["locus_base"] == "A"]
        out[sample] = {
            "local_ref_consensus_around": refseq[FLANK - 10: FLANK + 11],
            "ref_base_here": ref_base,
            "n_primary_reads": len(readinfo),
            "alt_reads": alt_reads,
            "ref_reads_mismatch_counts": sorted(x["num_mismatches_bq25"] for x in readinfo if x["locus_base"] != "A"),
            "reads_with_del_near": sum(x["del_events"] for x in readinfo),
        }
        # per-position window scan: count non-consensus bases per column (neighbor clutter)
        win = []
        for off in range(-10, 11):
            p = POS0 + off
            cnt = collections.Counter()
            for r in readinfo_all(reads, span_lo, span_hi, p):
                cnt[r] += 1
            win.append({"pos": p + 1, "counts": dict(cnt)})
        out[sample]["window_21bp"] = win

    # read table detail (tumor alt only) including mates
    print(json.dumps(out, indent=1))

def readinfo_all(reads, span_lo, span_hi, p):
    res = []
    for r in reads:
        if r.is_secondary or r.is_supplementary:
            continue
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp == p:
                res.append(r.query_sequence[qp])
                break
    return res

if __name__ == "__main__":
    main()