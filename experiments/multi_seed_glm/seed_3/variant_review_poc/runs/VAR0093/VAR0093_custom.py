import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

chrom, pos, ref, alt = "chr15", 24163947, "G", "T"
locus = (chrom, pos - 1)  # 0-based

for name, fh in (("TUMOR", open_tumor()), ("NORMAL", open_normal())):
    print(f"==== {name} pileup at {chrom}:{pos} ====")
    base_count = {}
    reads_at = []
    for col in fh.pileup(chrom, pos - 1, pos, truncate=True, stepper="nofilter",
                         min_baseq=0, min_mq=0, max_depth=10000):
        for pr in col.pileups:
            if pr.is_refskip or pr.is_del:
                base = "del/refskip"
            else:
                base = pr.alignment.query_sequence[pr.query_position]
            base_count[base] = base_count.get(base, 0) + 1
            if base == alt:
                a = pr.alignment
                qpos = pr.query_position
                print(f"  ALT read {a.query_name} start={a.reference_start+1} pos_in_read={qpos+1} "
                      f"read_len={a.query_length} cig={a.cigarstring[:60]} mapq={a.mapping_quality} "
                      f"nm={a.get_tag('NM') if a.has_tag('NM') else None} flag={a.flag} "
                      f"bq={a.query_qualities[qpos]} mate_ref={a.next_reference_start+1} "
                      f"read1={a.is_read1} endDistFwd={a.query_length-qpos-1} endDistRev={qpos}")
    print("  base counts:", base_count)
    # NM distribution for ref reads
    nms = []
    for col in fh.pileup(chrom, pos - 1, pos, truncate=True, stepper="nofilter",
                         min_baseq=0, min_mq=0, max_depth=10000):
        for pr in col.pileups:
            if not (pr.is_refskip or pr.is_del):
                a = pr.alignment
                if a.query_sequence[pr.query_position] == ref:
                    nms.append(a.get_tag("NM") if a.has_tag("NM") else None)
    print(f"  ref reads NM: n={len(nms)} min/max={min(nms)}/{max(nms)}")
    fh.close()