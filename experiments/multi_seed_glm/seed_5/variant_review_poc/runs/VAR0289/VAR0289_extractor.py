import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr7", 130174400, "G", "A"
pos0 = POS - 1
out = {}

def neigh(bam, name):
    # count all bases in a 11bp window around the site, per strand
    rows = []
    alts_nearby = collections.Counter()
    for col in bam.pileup(CHROM, pos0-5, pos0+6, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        p = col.reference_pos
        bases = collections.Counter()
        for r in col.pileups:
            if r.is_del or r.is_refskip: continue
            q = r.alignment.query_sequence[r.query_position]
            strand = '-' if r.alignment.is_reverse else '+'
            bases[(q, strand)] += 1
        nonref = sum(v for (q, s), v in bases.items() if q != "G")
        rows.append({"pos": p+1, "counts": {f"{q}{s}": v for (q, s), v in sorted(bases.items())},
                     "depth": sum(bases.values())})
        if abs(p - pos0) <= 10 and "A" in [q for (q, s) in bases]:
            for (q, s), v in bases.items():
                if q == "A": alts_nearby[(p+1, s)] += v
    out[name] = rows
    return alts_nearby

bam = open_tumor(); an = neigh(bam, "tumor"); bam.close()
b = open_normal(); bn = neigh(b, "normal"); b.close()
out["tumor_A_by_pos_strand"] = {f"{p}:{s}": v for (p, s), v in sorted(an.items())}
# count any A in normal window
normalA = collections.Counter()
for row in out["normal"]:
    for k, v in row["counts"].items():
        if k.startswith("A"): normalA[(row["pos"], k)] += v
out["normal_A_by_pos_strand"] = {f"{p}:{k}": v for (p, k), v in sorted(normalA.items())}
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0289/neigh.json", "w") as f:
    json.dump(out, f, indent=1)
print("window rows tumor/normal:", len(bt := out["tumor"]), len(bn))
print("tumor A>per pos:", out["tumor_A_by_pos_strand"])
print("normal A>per pos:", out["normal_A_by_pos_strand"])
for row in out["tumor"]:
    if row["pos"] == POS:
        print("tumor site counts:", row["counts"], "depth", row["depth"])
