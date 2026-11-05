import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

POS0 = 37614557
for bam, tag in ((bam_access.open_tumor(), "tumor"), (bam_access.open_normal(), "normal")):
    for col in bam.pileup("chr15", POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if pr.query_position is None:
                continue
            if aln.query_sequence[pr.query_position].upper() != "A":
                continue
            nm = int(aln.get_tag("NM")) if aln.has_tag("NM") else None
            print(tag, aln.query_name[:40], "strand", "-" if aln.is_reverse else "+",
                  "nm", nm, "start", int(aln.reference_start),
                  "cigar", aln.cigarstring, "len_q", len(aln.query_sequence),
                  "len_qual", (len(aln.query_qualities) if aln.query_qualities is not None else None))
            for rp, qp, s in aln.get_aligned_pairs(with_seq=True):
                if s is not None and s.islower() and qp is not None and qp < len(aln.query_sequence):
                    bq = int(aln.query_qualities[qp]) if aln.query_qualities is not None else None
                    enddist = min(qp, len(aln.query_sequence) - 1 - qp)
                    print("   mm refpos", rp, "ref", s.upper(), "read",
                          aln.query_sequence[qp].upper(), "bq", bq, "end_dist", enddist)
    bam.close()