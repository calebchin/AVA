import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access, pysam
print("pysam", pysam.__version__, flush=True)
bam = bam_access.open_tumor()
print("opened", flush=True)
n = 0
for c in bam.pileup("chr12", 65861039, 65861040, truncate=True, stepper="nofilter",
                    max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if c.reference_pos != 65861039:
        continue
    for pr in c.pileups:
        aln = pr.alignment
        n += 1
        qpos = pr.query_position
        cig = aln.cigarstring
        nm = aln.get_tag("NM") if aln.has_tag("NM") else None
        print(n, aln.query_name[-6:] if aln.query_name else None, "qpos", qpos,
              "base", (aln.query_sequence[qpos].upper() if qpos is not None and aln.query_sequence else None),
              "rev", aln.is_reverse, "cig", cig, "nm", nm, flush=True)
print("total", n, flush=True)
bam.close()