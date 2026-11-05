"""Quantify: are alt-read fragment starts clustered relative to ref-read starts?
Also read-cycle position of the locus base for ref vs alt reads.
"""
import sys
from collections import Counter
import statistics as st

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr1", 28190249

for sample, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    starts_ref, starts_alt, cycles_ref, cycles_alt = [], [], [], []
    strand_ref, strand_alt = Counter(), Counter()
    for r in bam.fetch(CHROM, POS0, POS0 + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp == POS0:
                b = r.query_sequence[qp].upper()
                cycle = qp - r.query_alignment_start
                if b == "G":
                    starts_ref.append(r.reference_start)
                    cycles_ref.append(cycle)
                    strand_ref["+" if not r.is_reverse else "-"] += 1
                elif b == "A":
                    starts_alt.append(r.reference_start)
                    cycles_alt.append(cycle)
                    strand_alt["+" if not r.is_reverse else "-"] += 1
                break
    print(f"== {sample} ==")
    print(f"  ref frags start-pos min/max/spread: min={min(starts_ref) if starts_ref else None} max={max(starts_ref) if starts_ref else None} n={len(starts_ref)}")
    sc = Counter(starts_ref)
    print(f"  ref distinct starts={len(sc)} top starts={sc.most_common(8)}")
    print(f"  ref cycle spread: min={min(cycles_ref)} max={max(cycles_ref)}")
    print(f"  alt starts={sorted(starts_alt)} n={len(starts_alt)} distinct={len(set(starts_alt))}")
    print(f"  alt cycles={sorted(cycles_alt)}")
    print(f"  ref strands={dict(strand_ref)} alt strands={dict(strand_alt)}")
    bam.close()