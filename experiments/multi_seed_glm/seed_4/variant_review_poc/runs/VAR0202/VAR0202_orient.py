"""VAR0202: is_read1 / strand composition of reads at the site, ref vs alt."""
import importlib.util, json
from collections import Counter

spec = importlib.util.spec_from_file_location(
    "bam_access",
    "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts/bam_access.py")
bam_access = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bam_access)

CHROM, ZPOS = "chr19", 14419592 - 1

def base_at(r, p0):
    for qp, rp in r.get_aligned_pairs():
        if rp == p0:
            return None if qp is None else r.query_sequence[qp]
    return None

fh = bam_access.open_tumor()
reads = [r for r in fh.fetch(CHROM, ZPOS, ZPOS + 1)
         if not (r.is_secondary or r.is_supplementary or r.is_duplicate)]
comp = {"G_fwd_r1": 0, "G_fwd_r2": 0, "G_rev_r1": 0, "G_rev_r2": 0,
        "T_fwd_r1": 0, "T_fwd_r2": 0, "T_rev_r1": 0, "T_rev_r2": 0}
for r in reads:
    b = base_at(r, ZPOS)
    if b not in ("G", "T"):
        continue
    strand = "fwd" if not r.is_reverse else "rev"
    readn = "r1" if r.is_read1 else "r2"
    comp[f"{b}_{strand}_{readn}"] += 1
print(json.dumps(comp))
json.dump(comp, open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0202/strand_read1_composition.json", "w"), indent=2)

# also: read-length distribution (are these ~80bp reads?)
lens = Counter()
for r in reads:
    lens[r.query_alignment_length] += 1
print("alignment lengths:", dict(sorted(lens.items())))
json.dump(dict(sorted(lens.items())), open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0202/read_lengths.json", "w"))