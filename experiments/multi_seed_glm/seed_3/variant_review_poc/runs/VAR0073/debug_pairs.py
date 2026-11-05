import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

def cb(bam, name):
    for col in bam.pileup("chr15", 70449439, 70449441, truncate=False, stepper="nofilter",
                          max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != 70449439:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            seq = aln.query_sequence
            qpos = pr.query_position
            if seq is None or qpos is None:
                continue
            if seq[qpos].upper() != "G":
                continue
            print(f"--- {name} alt read: start={aln.reference_start} end_ref={aln.reference_end} "
                  f"qlen(aln)={aln.query_length} len(seq)={len(seq)} cig={aln.cigarstring} rev={aln.is_reverse}")
            pairs = aln.get_aligned_pairs(with_seq=True)
            for q, r, rb in pairs:
                a = seq[q] if (q is not None and q < len(seq)) else "?"
                line = f"q={q} r={r} ref={rb} altread={a}"
                if q is not None and rb and rb.upper() in "ACGT" and a.upper() != rb.upper():
                    line += "   <== MISMATCH"
                print(line)
            break

cb(bam_access.open_tumor(), "TUMOR")
