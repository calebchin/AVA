import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

chrom, pos, ref, alt = "chr10", 115405496, "G", "T"
for name, fh in (("TUMOR", open_tumor()), ("NORMAL", open_normal())):
    print(f"=== {name} ===")
    for read in fh.fetch(chrom, pos-1, pos):
        if not read.is_unmapped and read.alignment_start if False else read.reference_start is None:
            continue
        if not read.is_unmapped and read.reference_end and read.reference_start <= pos-1 < read.reference_end:
            seq = read.query_sequence
            qual = read.query_qualities
            rp = pos - 1 - read.reference_start
            # adjust for indels
            qpos = None
            for qp, rp2 in read.get_aligned_pairs(matches_only=True):
                if rp2 == pos-1:
                    qpos = qp
                    break
            base = seq[qpos] if qpos is not None else "?"
            bq = qual[qpos] if qpos is not None else None
            alt_support = (base == alt)
            mate_ref = read.next_reference_start
            print(f"{'ALT' if alt_support else '   '} qname={read.query_name} flag={read.flag} strand={'+' if not read.is_reverse else '-'} start={read.reference_start+1} end={read.reference_end} base={base} bq={bq} mq={read.mapping_quality} nm={read.get_tag('NM') if read.has_tag('NM') else '?'} mate={mate_ref+1 if mate_ref>0 else '-'} dup={read.is_duplicate} clip={read.query_alignment_end-read.query_alignment_length}" if alt_support else f"ref qname={read.query_name} base={base}")
    fh.close()
