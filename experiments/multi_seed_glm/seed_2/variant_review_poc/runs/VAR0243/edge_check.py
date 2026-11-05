#!/usr/bin/env python
"""Follow-up: quantify read-edge geometry at chr20:40726689 (C>T).
Is the alt read right-edge (ref_end=40726690) over-represented among ALT reads vs REF reads?
Also: base identity among those edge reads at the penultimate position.
"""
import os, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr20", 40726689, "C", "T"
POS0 = POS1 - 1


def scan(bam, tag):
    n = 0
    right_end = collections.Counter()
    left = []
    penult_base_by_edge = collections.Counter()
    ends_all = collections.Counter()
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            n += 1
            base = aln.query_sequence[qpos].upper()
            ref_end1 = 1 + aln.reference_end          # 1-based last aligned ref pos
            ref_start1 = 1 + aln.reference_start      # 1-based first aligned ref pos
            ends_all[ref_end1] += 1
            right_end[(base, ref_end1)] += 1
            qlen = aln.query_length or len(aln.query_sequence)
            if qpos == qlen - 2:
                penult_base_by_edge[base] += 1
            left.append((base, ref_start1, ref_end1))
    print(f"--- {tag} (n={n}) ---")
    print(f"  distribution of reads' last-aligned ref position (top 8): "
          f"{[(k, v) for k, v in ends_all.most_common(8)]}")
    n_at_edge = sum(v for (b, e), v in right_end.items() if e == POS1 + 1)
    n_alt_edge = sum(v for (b, e), v in right_end.items() if e == POS1 + 1 and b == ALT)
    n_ref_edge = sum(v for (b, e), v in right_end.items() if e == POS1 + 1 and b == REF)
    n_alt_tot = sum(v for (b, e), v in right_end.items() if b == ALT)
    print(f"  reads whose aligned span ends at {(POS1+1)}: total={n_at_edge} "
          f"({n_at_edge/n:.3f} of all)  REF={n_ref_edge} ALT={n_alt_edge} of ALT-total={n_alt_tot}")
    print(f"  base composition at penultimate base (qpos==qlen-2): {dict(penult_base_by_edge)}")


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    scan(bt, "TUMOR")
    scan(bn, "NORMAL")
    bt.close(); bn.close()


if __name__ == "__main__":
    main()