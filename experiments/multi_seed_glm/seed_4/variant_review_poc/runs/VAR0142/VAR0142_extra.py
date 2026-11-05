"""Custom read-level context check for VAR0142 chr8:138692120 A>G.

Modified view on top of the shared extractor: instead of only the alt-flagged
reads, look at ALL reads overlapping the locus and characterize how base identity
at the locus relates to read-end distance, per sample.
"""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr8", 138692120, "A", "G"
idx0 = POS - 1  # 0-based


def survey(path_fn, name):
    with path_fn() as sam:
        rows = []
        for r in sam.fetch(CHROM, idx0, idx0 + 1):
            if r.is_unmapped or r.mapping_quality == 0:
                continue
            seq = r.query_sequence
            pos = r.get_reference_positions()
            if pos is None:
                continue
            try:
                off = pos.index(idx0)
            except ValueError:
                continue
            base = seq[off] if off < len(seq) else "-"
            end_dist = min(off, len(seq) - 1 - off)
            rows.append((base, end_dist, r.mapping_quality, r.is_reverse))
        base_at = {"A": 0, "C": 0, "G": 0, "T": 0}
        near_end_alt = 0
        near_end_total = 0
        for base, end_dist, mq, rev in rows:
            if base in base_at:
                base_at[base] += 1
            if end_dist <= 5:
                near_end_total += 1
                if base == ALT:
                    near_end_alt += 1
        print(f"{name}: overlapping={len(rows)} bases={base_at} "
              f"nearEnd<=5 total={near_end_total} alt={near_end_alt}")


survey(open_tumor, "TUMOR")
survey(open_normal, "NORMAL")