import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS = "chr15", 61397584  # 1-based; ref G -> alt T
IDX = POS - 1

for name, fh in (("tumor", open_tumor()), ("normal", open_normal())):
    print(f"=== {name} ===")
    for r in fh.fetch(CHROM, IDX, IDX + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        if r.mapq < 30:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        if seq is None:
            continue
        base = None
        bq = None
        for qpos, refpos in r.get_aligned_pairs(matches_only=True):
            if refpos == IDX:
                base = seq[qpos]
                bq = qual[qpos] if qual is not None else None
        if base != "T":
            continue
        # context: aligned bases +/- 10 around site
        ctx = ""
        for qpos, refpos in r.get_aligned_pairs(matches_only=True):
            if IDX - 12 <= refpos <= IDX + 12:
                mark = "*" if refpos == IDX else ("-" if seq[qpos] != "G".replace("G","G") else "")
                ctx += seq[qpos]
        print(f"start={r.reference_start} strand={'+' if not r.is_reverse else '-'} mapq={r.mapq} bq={bq} nm={r.get_tag('NM') if r.has_tag('NM') else None} cigar={r.cigarstring} ctx[ref12-idx+12]={ctx}")
    # also count alt by strand at mapq>=30 vs below