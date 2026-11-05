import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access, pysam
POS0 = 31087591
bam = bam_access.open_tumor()
for aln in bam.fetch("chr5", POS0, POS0+1):
    if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
        continue
    qs = aln.query_sequence
    pairs = aln.get_aligned_pairs()
    at = [(p,qp) for p,qp in pairs if p==POS0]
    # mate info
    mate_cov = (aln.next_reference_start is not None and aln.next_reference_start <= POS0 < aln.next_reference_start + max(aln.query_length or 0,0))
    print(aln.query_name[:12], "rev", aln.is_reverse, "seq?", qs is not None,
          "at_site", at, "mate_start", aln.next_reference_start,
          "insert", aln.template_length, "qlen", aln.query_length)
