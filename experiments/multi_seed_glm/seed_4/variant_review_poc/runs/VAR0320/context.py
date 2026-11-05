"""Build exact 1-based reference context string from tumor consensus; then merge
custom extras into evidence.json."""
import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor

bam = open_tumor()
START, END = 19289706, 19289730
counts = {}
for r in bam.fetch("chr16", START - 1, END):
    if r.is_secondary or r.is_supplementary or r.is_duplicate:
        continue
    qp = r.get_reference_positions(full_length=True)
    for i, p in enumerate(qp):
        if p is not None and p + 1 in range(START, END + 1):
            counts.setdefault(p + 1, {}).setdefault(r.query_sequence[i].upper(), 0)
            counts[p + 1][r.query_sequence[i].upper()] += 1
ctx = {}
for p in range(START, END + 1):
    b, n = max(counts[p].items(), key=lambda kv: kv[1])
    tot = sum(counts[p].values())
    ctx[p] = (b, n, tot)
s1 = "".join(ctx[p][0] for p in range(START, 19289722 + 1))
span = "".join(ctx[p][0] for p in range(19289708, 19289722 + 1))

base = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0320/evidence.json"
ev = json.load(open(base))
cx = ev["custom_extra"]
cx["reference_context_1based_19289706_19289730"] = "".join(ctx[p][0] for p in range(START, END + 1))
cx["alt_read_T_homopolymer"]["ref_bases_in_span"] = span
cx["ref_context_1based_19289706_19289722"] = s1
json.dump(ev, open(base, "w"), indent=2)
print("context 19289706-19289722 (site at 9th char:", s1[8], "):", s1)
print("span 19289708-19289722:", span)