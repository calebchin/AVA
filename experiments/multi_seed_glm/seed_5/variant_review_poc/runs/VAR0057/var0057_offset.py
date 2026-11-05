#!/usr/bin/env python
"""Per-read bases across offsets -10..+10 at the locus; find reads disagreeing with consensus."""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, P0 = "chr4", 114651203
BF = bam_access.open_tumor()
ALT_NAMES = {"K00139:315:HKKFGBBXX:5:2215:29034:24364",
             "K00139:315:HKKFGBBXX:7:1222:1284:49117",
             "K00139:315:HKKFGBBXX:7:2219:26791:39606",
             "K00139:315:HKKFGBBXX:3:1113:12317:47377"}
start, end = P0 - 10, P0 + 11
grid = {}  # read name -> {rel: (base,bq)}
for col in BF.pileup(CHROM, start, end, truncate=True, stepper="nofilter",
                     max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
    rel = col.reference_pos - P0
    for pr in col.pileups:
        a = pr.alignment
        qp = pr.query_position
        if qp is None or a.query_sequence is None:
            continue
        bq = int(a.query_qualities[qp]) if a.query_qualities is not None else -1
        grid.setdefault(a.query_name, {})[rel] = (a.query_sequence[qp].upper(), bq, a.has_tag("NM") and int(a.get_tag("NM")))
BF.close()

cons = {}
for rel in range(-10, 11):
    c = collections.Counter(d[rel][0] for n, d in grid.items() if rel in d)
    cons[rel] = c.most_common(1)[0][0] if c else None

out = dict(consensus=cons, alt_profile={}, nonconsensus_by_offset={}, alt_mism=[], )
for rel in range(-10, 11):
    diffs = [(n, d[rel]) for n, d in grid.items() if rel in d and d[rel][0] != cons[rel]]
    out["nonconsensus_by_offset"][rel] = [{"name": n, "base": b[0], "bq": b[1], "nm": b[2], "is_altread": n in ALT_NAMES, "altread_profile": n in grid and grid[n].get(0, (None,))[0] == "T"} for n, b in diffs]
for n in sorted(ALT_NAMES):
    d = grid.get(n)
    out["alt_profile"][n] = d if d is None else {str(k): v[0] for k, v in sorted(d.items())}
json.dump(out, open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0057/offsets.json", "w"), indent=2)
print(json.dumps(out, indent=2))