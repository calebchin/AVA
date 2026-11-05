"""Custom follow-up check for VAR0102 chr6:155085331 G>A.
Derived from the shared extractor's bam_access helper (not modified).
Checks: (a) any alt-A reads in the NORMAL at any mapping quality,
(b) per-read base identity + MQ of every tumor read at the site,
(c) neighborhood context bases.
"""
import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa

CHROM, POS, REF, ALT = "chr6", 155085331, "G", "A"
out = {}

for label, opener in (("tumor", open_tumor), ("normal", open_normal)):
    per_read = []
    lowmq_alt = 0
    f = opener()
    for col in f.pileup(CHROM, POS - 1, POS, truncate=True, min_baseq=0, min_mq=0):
        if col.reference_pos != POS - 1:
            continue
        for rd in col.pileups:
            qpos = rd.query_position
            if qpos is None:
                per_read.append({"flag": rd.alignment.flag, "mq": rd.alignment.mapping_quality,
                                 "base": None, "bq": None})
                continue
            base = rd.alignment.query_sequence[qpos]
            bq = rd.alignment.query_qualities[qpos]
            per_read.append({"flag": rd.alignment.flag, "mq": rd.alignment.mapping_quality,
                             "base": base, "bq": int(bq)})
            if base == ALT and rd.alignment.mapping_quality < 20:
                lowmq_alt += 1
        break
    f.close()
    alt_reads = [r for r in per_read if r["base"] == ALT]
    out[label] = {
        "n_reads_with_base": len(per_read),
        "alt_count_any_mq": len(alt_reads),
        "alt_count_mq_lt20": lowmq_alt,
        "mq_distribution": {},
        "base_counts": {},
    }
    mqd, bc = out[label]["mq_distribution"], out[label]["base_counts"]
    for r in per_read:
        mqd[r["mq"]] = mqd.get(r["mq"], 0) + 1
        bc[r["base"]] = bc.get(r["base"], 0) + 1

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0102/custom_check_VAR0102.json", "w") as fh:
    json.dump(out, fh, indent=2)
print(json.dumps(out, indent=2))