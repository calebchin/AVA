"""VAR0330 custom context check v2."""
import sys
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

POS = 80867136
CHROM = "chr12"
W = 12

# reference sequence around locus for context
for f, name in ((bam_access.open_tumor(), "TUMOR"), (bam_access.open_normal(), "NORMAL")):
    print(f"--- {name} pileup {POS-W}..{POS+W} ---")
    for col in f.pileup(CHROM, POS - 1 - W, POS + W, stepper="nofilter",
                        min_baseq=0, min_mapping_quality=0, ignore_overlaps=False):
        refpos = col.reference_pos + 1
        if not (POS - W <= refpos <= POS + W):
            continue
        bases = Counter()
        for pr in col.pileups:
            seg = pr.alignment
            if pr.is_del or pr.is_refskip:
                bases["*del*"] += 1
                continue
            q = pr.query_position
            if q is None:
                continue
            bases[seg.query_sequence[q]] += 1
        try:
            nindel = col.get_num_indels()
        except Exception:
            nindel = "?"
        tag = "  <-- VARIANT SITE" if refpos == POS else ""
        print(f"pos {refpos}: depth={col.n} {dict(bases)} indels={nindel}{tag}")
    print()