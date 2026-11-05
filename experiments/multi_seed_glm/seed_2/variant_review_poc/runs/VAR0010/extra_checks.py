import sys, collections, json, time
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

POS = 12306363  # 0-based center
LO, HI = POS - 6, POS + 7

def scan(fh, tries=4):
    for t in range(tries):
        try:
            ctx = collections.defaultdict(collections.Counter)
            for r in fh.fetch("chr17", LO, HI):
                if r.is_secondary or r.is_supplementary or r.is_duplicate or r.mapping_quality < 20:
                    continue
                for qpos, refpos in r.get_aligned_pairs(matches_only=True):
                    if LO <= refpos < HI and qpos is not None:
                        ctx[refpos][r.query_sequence[qpos].upper()] += 1
            return dict(ctx)
        except Exception as e:
            err = e
            time.sleep(2)
    raise err

out = {}
for name, op in (("tumor", open_tumor), ("normal", open_normal)):
    for t in range(3):
        try:
            ctx = scan(op())
            break
        except Exception as e:
            last = e
            time.sleep(3)
    else:
        raise last
    out[name] = {str(p + 1): dict(cnt) for p, cnt in sorted(ctx.items())}

res = {"neighbor_base_counts": out}
with open("extra_checks.json", "w") as f:
    json.dump(res, f, indent=2)
print(json.dumps(res, indent=2))
