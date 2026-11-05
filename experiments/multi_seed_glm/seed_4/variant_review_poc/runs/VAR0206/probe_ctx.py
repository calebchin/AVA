#!/usr/bin/env python
"""Deep look: reference sequence (if available), full read sequences for alt reads,
and neighboring pileup at chr4:95717639-95717660 to detect alignment-shift repeats."""
import sys, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

chrom, pos1 = "chr4", 95717649
pos0 = pos1 - 1

bt = bam_access.open_tumor()
# 1) reference sequence from BAM header?
try:
    rseq = bt.get_reference_sequence(chrom)
    if rseq:
        lo, hi = pos0 - 12, pos0 + 12
        print("REF around (1-based %d-%d): %s" % (lo + 1, hi,
              rseq[lo:hi]))
        print("        (variant bracketed [ ])")
        print("                    %s" % (rseq[lo:pos0] + "[" + rseq[pos0] + "]" + rseq[pos0+1:hi]))
    else:
        print("no reference sequence in BAM header")
except Exception as e:
    print("no ref seq:", e)

# 2) full read sequence + quals for every read covering variant (primary, non-dup)
def collect(bam, label):
    print(f"===== {label} =====")
    out = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_qcfail or aln.is_duplicate:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            # reference-aligned window: what does this read carry at variant +-9 in ref coords?
            s = aln.query_sequence.upper()
            q = aln.query_qualities
            base = s[qpos]
            # get aligned pairs to map ref pos -> query pos accurately
            pairs = aln.get_aligned_pairs(with_seq=False, matches_only=False)  # (query_pos, ref_pos)
            refpos = {rp: qp for qp, rp in pairs if qp is not None and rp is not None}
            qp0 = refpos.get(pos0)
            seq_win = ""
            for rp in range(pos0 - 9, pos0 + 10):
                qp = refpos.get(rp)
                if qp is None:
                    seq_win += "-"
                else:
                    seq_win += s[qp]
            qualv = int(q[qp0]) if (q is not None and qp0 is not None) else None
            # full read sequence and qual at variant
            out.append(dict(name=aln.query_name[-12:], strand="-" if aln.is_reverse else "+",
                            base=base, bq=qualv, mapq=int(aln.mapping_quality),
                            nm=("NM", int(aln.get_tag("NM"))) if aln.has_tag("NM") else None,
                            rstart=aln.reference_start, rend=aln.reference_end,
                            len=aln.query_length,
                            refwin=seq_win,
                            qseq10=s[max(0, qp0-5):qp0+6] if qp0 is not None else None,
                            cigar=aln.cigarstring))
        break
    for r in sorted(out, key=lambda x: (x["refwin"][:9], x["base"])):
        print(f"{r['name']} {r['strand']} {r['base']} bq={r['bq']} mq={r['mapq']} nm={r['nm'][1] if r['nm'] else '-'} "
              f"span={r['rstart']}-{r['rend']} len={r['len']}")
        print(f"    refwin(-9..+9): {r['refwin']}   | var at center")
    print()

collect(bt, "TUMOR"); bt.close()
bn = bam_access.open_normal()
collect(bn, "NORMAL"); bn.close()