# Phase the 5 VAR0125 alt reads across 155025113/114, 155025138, 155025167 and
# reconstruct normal haplotypes at the two germline-het sites.
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM = "chr6"
SITES = [155025113, 155025114, 155025138, 155025167]  # 1-based


def readname(aln):
    return aln.query_name + ("#" if aln.is_read2 else "#1")


def fetch(name, bam):
    base_at = {}
    for s1 in SITES:
        p0 = s1 - 1
        for col in bam.pileup(CHROM, p0, p0 + 1, truncate=True, stepper="nofilter",
                              max_depth=1000000, min_base_quality=0,
                              ignore_overlaps=False):
            if col.reference_pos != p0:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                    continue
                q = pr.query_position
                b = aln.query_sequence[q].upper() if (q is not None and aln.query_sequence) else "-"
                base_at.setdefault(readname(aln), {})[s1] = b
    return base_at

t = fetch("TUMOR", open_tumor())
n = fetch("NORMAL", open_normal())

print("TUMOR alt reads (T@114):")
print(f"{'read':>40} {SITES[0]:>11} {SITES[1]:>11} {SITES[2]:>11} {SITES[3]:>11}")
for rn, d in t.items():
    if d.get(155025114) == "T":
        print(f"{rn:>40} {[d.get(s, '-') for s in SITES]}")

# normal haplotypes spanning all het sites
cnt = collections.Counter(tuple(d.get(s, "-") for s in SITES) for d in n.values())
print("NORMAL haplotypes (113,114,138,167):", dict(cnt))
cnu = collections.Counter(tuple(d.get(s, "-") for s in (155025138, 155025167)) for d in n.values())
print("NORMAL (138,167):", dict(cnu))
ct = collections.Counter(tuple(d.get(s, "-") for s in (155025138, 155025167)) for d in t.values())
print("TUMOR  (138,167):", dict(ct))