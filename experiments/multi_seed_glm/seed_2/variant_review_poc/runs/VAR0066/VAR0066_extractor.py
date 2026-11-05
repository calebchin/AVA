"""VAR0066 custom check: direct base-count at chr9:5817180 and ±1 bp context.
No modification to shared scripts; uses bam_access helper read-only."""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

POS = 5817180  # 1-based
out = {}
for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    fh = opener()
    counts = {}
    for dp in (POS - 1, POS, POS + 1):
        pos0 = dp - 1
        c = collections.Counter()
        for pileupcol in fh.pileup("chr9", pos0, pos0 + 1, truncate=False,
                                   stepper="nofilter", min_base_quality=0):
            if pileupcol.reference_pos != pos0:
                continue
            for r in pileupcol.pileups:
                if r.is_del or r.is_refskip:
                    c["del_or_skip"] += 1
                    continue
                c[r.alignment.query_sequence[r.query_position].upper()] += 1
        counts[str(dp)] = dict(c)
    out[name] = counts
    fh.close()
print(json.dumps(out, indent=1))
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0066/custom_context.json", "w") as f:
    json.dump(out, f, indent=1)