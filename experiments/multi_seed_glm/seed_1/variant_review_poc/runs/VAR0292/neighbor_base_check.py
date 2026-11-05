"""Scratch: base composition at ref positions 105771478 (offset +47), 105771473 (+42),
105771453 (+22) in tumor & normal, split by candidate-allele class where possible."""

import sys, collections as cl
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0292")
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

for target_pos0 in (105771473, 105771453, 105771478):  # 1-based: 105771474, 105771454, 105771479
    print("### ref pos", target_pos0 + 1)
    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        counts = cl.Counter(); by_mapq = cl.defaultdict(cl.Counter)
        for col in bam.pileup("chr14", target_pos0, target_pos0 + 1, truncate=True,
                              stepper="nofilter", max_depth=1_000_000,
                              min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != target_pos0:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                    continue
                qp = pr.query_position
                if qp is None or aln.query_sequence is None:
                    continue
                b = aln.query_sequence[qp].upper()
                q = int(aln.mapping_quality)
                counts[b] += 1
                by_mapq[b][q] += 1
        bam.close()
        print(f"  {tag}: counts={dict(counts)}")
        for b in sorted(by_mapq):
            print(f"    base {b}: mapq hist={dict(sorted(by_mapq[b].items()))}")