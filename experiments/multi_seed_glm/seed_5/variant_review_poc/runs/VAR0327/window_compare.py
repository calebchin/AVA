import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM = "chr5"
POS0 = 77993443
W = 200
start, end = POS0 - W, POS0 + W + 1

def pileup_bam(bam):
    out = {}
    for col in bam.pileup(CHROM, start, end, stepper="nofilter", min_baseq=0, min_mq=0, truncate=False):
        rp = col.reference_pos
        c = collections.Counter()
        for pu in col.pileups:
            if pu.is_del:
                c["-"] += 1
            elif pu.is_refskip:
                c["N"] += 1
            elif not pu.alignment.is_secondary and not pu.alignment.is_supplementary:
                c[pu.alignment.query_sequence[pu.query_position]] += 1
        out[rp] = c
    return out

t = pileup_bam(open_tumor())
n = pileup_bam(open_normal())
print("position | tumor majority (depth) | normal majority (depth) | tumor non-majority")
diffs = []
for rp in sorted(t):
    d = sum(t[rp].values())
    if d < 20:
        continue
    tb, tc = t[rp].most_common(1)[0]
    nb, nc = n.get(rp, {}).most_common(1)[0] if rp in n and n[rp] else ("-", 0)
    if tb != nb:
        diffs.append((rp + 1, tb, d, tb in t[rp] and t[rp][tb], nb, nc, dict(t[rp])))
print(f"\npositions (depth>=20) where tumor majority base != normal majority base, in +/-{W}bp: {len(diffs)}")
for x in diffs:
    print("  ", x)

# also tumor positions where a minority base >= 10% (within-sample heterogeneity)
print("\ntumor positions with a non-majority base >=10% of depth (depth>=20):")
for rp in sorted(t):
    d = sum(t[rp].values())
    if d < 20:
        continue
    tc = t[rp]
    tot = d
    minor = [(b, v) for b, v in tc.most_common() if v / tot >= 0.10]
    if len(minor) > 1:
        print("  ", rp + 1, minor)
print("DONE")