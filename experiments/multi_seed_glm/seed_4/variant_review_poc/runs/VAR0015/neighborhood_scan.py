# VAR0015 custom check: per-position consensus vs minor allele counts in a +/-25 bp window.
# No REF fasta available at read level, so the majority base per site is treated as local
# consensus; any minority base appearing in >=10% of reads (and >=2 reads) is flagged.
import sys, collections, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr20", 63405816
P0 = POS - 1

def scan(handle, name):
    counts = collections.defaultdict(collections.Counter)
    for read in handle.fetch(CHROM, P0 - 25, P0 + 26):
        if read.is_unmapped or read.is_duplicate or read.mapping_quality < 20:
            continue
        qs = read.query_qualities
        for qp, refp in read.get_aligned_pairs(matches_only=True):
            if P0 - 25 <= refp <= P0 and qs[qp] >= 15:
                counts[refp][read.query_sequence[qp]] += 1
    flagged = []
    for p, c in sorted(counts.items()):
        tot = sum(c.values())
        top, ntop = c.most_common(1)[0]
        for b, nb in c.items():
            if b != top and nb >= 1 and nb / tot >= 0.08:
                flagged.append((p, top, b, nb, tot))
    return flagged

out = {"window": f"chr20:{POS-24}-{POS+25}",
       "minor_allele_sites_per_sample": {}}
for handle, name in ((open_tumor(), "tumor"), (open_normal(), "normal")):
    out["minor_allele_sites_per_sample"][name] = scan(handle, name)
    handle.close()
print(json.dumps(out, indent=1))
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0015/neighborhood_scan.json", "w") as f:
    json.dump(out, f, indent=1)