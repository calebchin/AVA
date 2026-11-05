"""Scratch: per-read MD mismatch offsets for alt vs ref reads at VAR0292 (tumor & normal),
to test for a shared divergent-haplotype (paralog) signature among alt reads."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0292")
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

from VAR0292_extractor import read_mismatch_detail  # my own copy

CHROM, POS = "chr14", 105771432
POS0 = POS - 1

for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    print("===", tag)
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qp].upper()
            if base not in ("T", "C"):
                continue
            n_mm, offs = read_mismatch_detail(aln, POS0)
            md = None
            try:
                md = aln.get_tag("MD")
            except KeyError:
                pass
            print(f"  {base} strand={'-' if aln.is_reverse else '+'} mapq={aln.mapping_quality} "
                  f"rs={aln.reference_start + 1} qlen={aln.query_length} NM={aln.get_tag('NM') if aln.has_tag('NM') else '?'} "
                  f"n_mm={n_mm} offsets={offs} MD={md}")
    bam.close()