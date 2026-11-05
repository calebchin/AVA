import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor
fh = open_tumor()
POS = 54239110
checked = mq_ok = qpos_found = 0
for read in fh.fetch("chr18", POS-60, POS+60):
    checked += 1
    if read.mapping_quality < 20 or read.is_duplicate:
        continue
    mq_ok += 1
    rps = {rp for rp, qp in read.get_aligned_pairs(matches_only=True)}
    if POS in rps:
        qpos_found += 1
        if qpos_found <= 3:
            try:
                print("sample: fwd", read.is_forward, "seq?", read.query_sequence is not None, "qual?", read.query_qualities is not None)
            except Exception as e:
                print("error inspecting read:", e)
print("checked", checked, "mq_ok", mq_ok, "qpos_found", qpos_found)
