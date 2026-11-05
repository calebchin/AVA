import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam, statistics

CHROM, POS, POS0 = "chr2", 227732226, 227732225

def scan(sample_name, fetch):
    n_reads = 0
    nm_vals = []
    alt_reads = []
    other_base_counts = {}
    for r in fetch:
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        n_reads += 1
        nm_vals.append(r.get_tag("NM") if r.has_tag("NM") else None)
        ref_aln = r.query_alignment_start, r.query_alignment_end
        seq = r.query_sequence
        qual = r.query_qualities
        ref_pos = r.reference_start
        # walk aligned pairs
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp == POS0:
                b = seq[qp]
                if b in ("A", "C", "G", "T"):
                    if b != "G":
                        other_base_counts[b] = other_base_counts.get(b, 0) + 1
                alt_reads.append({"strand": "-" if r.is_reverse else "+",
                                  "bq": qual[qp],
                                  "end_dist": min(qp - r.query_alignment_start,
                                                  r.query_alignment_end - 1 - qp),
                                  "nm": r.get_tag("NM") if r.has_tag("NM") else None,
                                  "start": ref_pos,
                                  "mapq": r.mapping_quality,
                                  "mate_start": r.next_reference_start,
                                  "len_q_end": r.query_alignment_end - r.query_alignment_start})
    print(f"--- {sample_name}: primary reads={n_reads}")
    if nm_vals:
        nm_nn = [x for x in nm_vals if x is not None]
        print("  NM distribution:", {v: nm_nn.count(v) for v in sorted(set(nm_nn))})
    print("  non-G bases at site:", other_base_counts)
    print(f"  read align length: not needed")

for name, fh in (("tumor", open_tumor()), ("normal", open_normal())):
    scan(name, fh.fetch(CHROM, POS0 - 60, POS0 + 60))
    fh.close()