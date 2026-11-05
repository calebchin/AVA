import sys, os
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access, pysam
from collections import Counter

CHROM, POS0, REF, ALT = "chr11", 127384986, "G", "T"

def dump(bam, name):
    print("=====", name)
    for col in bam.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0: continue
        ref_nm, alt_reads, ref_mqs = [], [], []
        for pr in col.pileups:
            aln = pr.alignment; qpos = pr.query_position
            base = aln.query_sequence[qpos].upper() if qpos is not None and aln.query_sequence else None
            try: nm = int(aln.get_tag("NM"))
            except KeyError: nm = None
            if base == ALT:
                seq = aln.query_sequence
                quals = aln.query_qualities
                qlen = len(seq)
                print("ALT read:", "strand", "-" if aln.is_reverse else "+",
                      "mapq", aln.mapping_quality, "nm", nm, "mate_starts", )
                # find other mismatch positions vs... we only have reference; use get_aligned_pairs
                aln_dict = aln.to_dict()
                print("   start", aln.reference_start, "read1?", aln.is_read1, "name", aln.query_name)
                print("   full seq:", seq)
                print("   quals:", ",".join(map(str, quals)) if quals else None)
                print("   cigar:", aln.cigarstring, "qlen", qlen, "qpos", qpos)
            else:
                ref_nm.append(nm); ref_mqs.append(aln.mapping_quality)
        print("ref NM dist:", Counter(ref_nm).most_common())
        print("ref MQ dist:", Counter(ref_mqs).most_common())

dump(bam_access.open_tumor(), "TUMOR")
dump(bam_access.open_normal(), "NORMAL")
