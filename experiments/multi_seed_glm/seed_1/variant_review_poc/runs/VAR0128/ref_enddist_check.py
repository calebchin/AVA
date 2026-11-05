import sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

pos0 = 115405496 - 1
bt = bam_access.open_tumor()
ed_ref, ed_all = [], []
for col in bt.pileup("chr10", pos0, pos0 + 1, truncate=True, stepper="nofilter",
                     max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != pos0:
        continue
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        if pr.query_position is None or aln.query_sequence is None:
            continue
        qpos = pr.query_position
        qlen = len(aln.query_sequence)
        ed = min(qpos, qlen - 1 - qpos)
        ed_all.append(ed)
        if aln.query_sequence[qpos].upper() == "G":
            ed_ref.append(ed)
bt.close()
ed_ref.sort()
n = len(ed_ref)
print("ref n:", n)
print("ref end_dist percentiles: min", ed_ref[0], "p25", ed_ref[n // 4], "median", ed_ref[n // 2],
      "p75", ed_ref[3 * n // 4], "max", ed_ref[-1], "mean", round(st.mean(ed_ref), 1))
print("frac ref reads <=30 of end:", round(sum(1 for d in ed_ref if d <= 30) / n, 3))
print("frac ref reads <=14 of end:", round(sum(1 for d in ed_ref if d <= 14) / n, 3))