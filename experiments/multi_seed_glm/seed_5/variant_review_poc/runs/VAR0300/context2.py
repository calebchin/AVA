"""Second custom view: read lengths, indel/CIGAR context near locus, cycle distribution
of alt vs ref support, and local base composition."""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor

CHROM, POS0 = "chr11", 70349167 - 1

bf = open_tumor()
reads = list(bf.fetch(CHROM, POS0-200, POS0+200))
prim = [r for r in reads if not r.is_unmapped and not r.is_secondary and not r.is_supplementary and not r.is_duplicate]

def ops(r):
    return [(op, l) for op, l in r.cigar if op in (1, 2)]

ref_lens, alt_lens = [], []
indel_carriers = []
alt_cycle, ref_cycle = [], []
for r in prim:
    ap = [p for p in r.get_aligned_pairs(matches_only=True) if p[1] == POS0]
    if not ap:
        continue
    qidx, rl = ap[0][0], r.query_length
    cyc = qidx / rl
    if r.query_sequence[qidx] == "A":
        alt_lens.append(rl); alt_cycle.append(round(cyc, 2))
    else:
        ref_lens.append(rl); ref_cycle.append(round(cyc, 2))
    if ops(r):
        indel_carriers.append(dict(name=r.query_name[:24], cigar=r.cigarstring[:40], rl=rl, ops=ops(r),
                                   strand="-" if r.is_reverse else "+"))

summary = dict(
    ref_read_len=collections.Counter(ref_lens).most_common(5),
    alt_read_len=collections.Counter(alt_lens).most_common(5),
    ref_cycle_median=sorted(ref_cycle)[len(ref_cycle)//2], ref_cycle_min=min(ref_cycle), ref_cycle_max=max(ref_cycle),
    alt_cycle=alt_cycle,
    n_reads_with_indel_near=len(indel_carriers), indel_carriers=indel_carriers[:12],
    n_primary_reads_spanning=len([r for r in prim if any(p[1]==POS0 for p in r.get_aligned_pairs(matches_only=True))]),
)
print(json.dumps(summary, indent=1, default=str))
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0300/context_report2.json", "w") as f:
    json.dump(summary, f, indent=1, default=str)