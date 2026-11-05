import sys, os
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

target = 72568376 - 1
for name, bam in [("tumor", bam_access.open_tumor()), ("normal", bam_access.open_normal())]:
    from collections import Counter
    ref_nm = []
    alt_reads = []
    fwd_err = rev_err = 0
    for col in bam.pileup("chr17", target, target+1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != target:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            qlen = aln.query_length or len(aln.query_sequence)
            end_dist = min(qpos, qlen - 1 - qpos)
            if base == "C":
                ref_nm.append(nm)
            elif base == "T":
                alt_reads.append(dict(read=aln.query_name, strand="-" if aln.is_reverse else "+",
                                      mapq=aln.mapping_quality, nm=nm, end_dist=end_dist,
                                      start=aln.reference_start, mate_start=aln.next_reference_start,
                                      seq=aln.query_sequence))
    print(name, "ref NM median/mean:", sorted(ref_nm)[len(ref_nm)//2] if ref_nm else None,
          round(sum(n for n in ref_nm if n is not None)/max(1,len(ref_nm)),2),
          "n_ref=", len(ref_nm))
    print(name, "ref NM dist:", dict(sorted(Counter(ref_nm).items())))
    for r in alt_reads:
        print(name, r)
