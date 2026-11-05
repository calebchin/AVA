#!/usr/bin/env python
"""Which molecules carry C at chr19:11556735 and chr19:11556736 (tumor)?
Reads only alignment handles via bam_access."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

SITE = [11556734, 11556735, 11556736]  # 1-based of interest (incl. candidate)


def qpos_of(a, p10):
    """0-based query index aligned to 1-based ref pos p10, else None."""
    return a.reference_start and None  # unused fallback


for tag, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    print(f"== {tag.upper()}")
    reads = {}
    for col in bam.pileup("chr19", 11556730, 11556740, truncate=True, stepper="nofilter",
                          max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        p1 = col.reference_pos + 1
        if p1 not in SITE:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
                continue
            if pr.query_position is None or a.query_sequence is None:
                continue
            bq = a.query_qualities[pr.query_position] if a.query_qualities is not None else -1
            reads.setdefault(a.query_name, {})[p1] = (a.query_sequence[pr.query_position].upper(), int(bq))
    alt0 = [n for n, d in reads.items() if d.get(11556735, ("",))[0] == "C"]
    alt1 = [n for n, d in reads.items() if d.get(11556736, ("",))[0] == "C"]
    print(f"C-reads at 11556735 (candidate): {sorted(alt0)}")
    print(f"C-reads at 11556736 (offset+1): {sorted(alt1)}")
    print(f"overlap of the two sets: {sorted(set(alt0) & set(alt1))}")
    for n in sorted(set(alt0) | set(alt1)):
        print(f"  {n}: {reads[n]}  rev={None}")
    # strand + start for each C-read at candidate
    print("detail for C-reads at candidate:")
    for col in bam.pileup("chr19", 11556734, 11556735, truncate=True, stepper="nofilter",
                          max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            a = pr.alignment
            if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
                continue
            if pr.query_position is None or a.query_sequence is None:
                continue
            if a.query_sequence[pr.query_position].upper() != "C":
                continue
            print(f"  {a.query_name} rev={a.is_reverse} start={a.reference_start+1} "
                  f"bq={int(a.query_qualities[pr.query_position]) if a.query_qualities else '?'} "
                  f"mapq={int(a.mapping_quality)}")
    bam.close()