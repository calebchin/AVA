import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

pos0 = 115405496 - 1
targets = {"K00139:315:HKKFGBBXX:7:2110:26202:38305",
           "K00139:315:HKKFGBBXX:3:1123:25613:30289",
           "K00139:315:HKKFGBBXX:3:2210:19452:14484"}
bt = bam_access.open_tumor()
for col in bt.pileup("chr10", pos0, pos0 + 1, truncate=True, stepper="nofilter",
                     max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != pos0:
        continue
    for pr in col.pileups:
        aln = pr.alignment
        if pr.query_position is None:
            continue
        qn = aln.query_name
        tag = "ALT" if qn in targets else "ref"
        if qn not in targets:
            continue
        qpos = pr.query_position
        print(qn)
        print("  cigar:", aln.cigartuples)
        print("  MD:", aln.get_tag("MD") if aln.has_tag("MD") else "NONE")
        print("  NM:", int(aln.get_tag("NM")), " bq:", int(aln.query_qualities[qpos]),
              " qpos:", qpos, " qlen:", len(aln.query_sequence))
        # context: print read bases around the variant
        s = max(0, qpos - 12)
        e = min(len(aln.query_sequence), qpos + 13)
        print("  window bases:", aln.query_sequence[s:e])
        print("  window quals:", list(aln.query_qualities[s:e]))
        # print ref side via MD decode later externally
bt.close()