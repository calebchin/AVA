"""Pass 2b for VAR0284: two-sample majority consensus over +/-35bp, then mismatch scan."""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402
import json

CHROM, POS0, REF, ALT = "chr2", 42934941 - 1, "C", "A"
WIN = 35
MIN_DEPTH = 10


def load(sam):
    reads = []
    for r in sam.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        rp = r.get_reference_positions()
        if not rp or POS0 not in rp:
            continue
        qi = rp.index(POS0)
        reads.append((r, rp, qi))
    return reads

t = open_normal(); n = open_normal()
t2 = open_tumor()
tr = load(open_tumor()); nr = load(t)
open_tumor  # noqa
for s in ():
    pass
# close handles
sam_t = open_tumor(); sam_t2 = None

def collect(reads):
    d = {}
    for r, rp, qi in reads:
        for p, i in zip(rp, range(r.query_length)):
            d.setdefault(p, []).append((r.query_name, r.query_sequence[i], int(r.query_qualities[i])))
    return d

td, nd = collect(tr), collect(nr)

consensus = {}
depths = {}
for p in sorted(set(td) | set(nd)):
    c = collections.Counter(b for _, b, _ in td.get(p, [])) + collections.Counter(b for _, b, _ in nd.get(p, []))
    tot = sum(c.values())
    depths[p] = tot
    if tot >= MIN_DEPTH:
        consensus[p] = c.most_common(1)[0][0]

rep = {"ref_depth": depths[POS0], "locus_counts": {"tumor": dict(collections.Counter(b for _, b, _ in td[POS0])),
                                                   "normal": dict(collections.Counter(b for _, b, _ in nd[POS0]))}}

# tumor alt reads: mismatches vs consensus outside the locus
alt_mism = []
for r, rp, qi in tr:
    b = r.query_sequence[qi]
    if b == ALT and r.query_qualities[qi] >= 20:
        mm = [(p + 1, b2, q) for p, i in zip(rp, range(r.query_length))
              if p != POS0 and p in consensus and r.query_sequence[i] != consensus[p]]
        alt_mism.append({"qname": r.query_name, "other_mismatch_positions": mm,
                         "n_mism": len(mm)})

# tumor ref reads mismatches for comparison
ref_mism = []
for r, rp, qi in tr:
    b = r.query_sequence[qi]
    if b == REF:
        mm = [1 for p, i in zip(rp, range(r.query_length))
              if p != POS0 and p in consensus and r.query_sequence[i] != consensus[p]]
        ref_mism.append(len(mm))

# positions with clear non-consensus support (>=2 reads, >=5% depth, both samples), excluding locus
hot = []
for p in sorted(consensus):
    if p == POS0:
        continue
    for name, d in (("tumor", td), ("normal", nd)):
        obs = d.get(p, [])
        noncons = [(qn, b, q) for qn, b, q in obs if b != consensus[p]]
        if len(noncons) >= 2 and len(noncons) / max(len(obs), 1) >= 0.05:
            hot.append({"pos_1based": p + 1, "sample": name, "consensus": consensus[p],
                        "depth": len(obs), "noncons_count": len(noncons),
                        "bases": dict(collections.Counter(b for _, b, _ in noncons))})

rep["tumor_alt_reads_mismatches_vs_consensus"] = alt_mism
rep["tumor_ref_read_mismatch_counts_median"] = sorted(ref_mism)[len(ref_mism) // 2] if ref_mism else None
rep["tumor_ref_read_mismatch_counts_mean"] = round(sum(ref_mism) / len(ref_mism), 2) if ref_mism else None
rep["hotspots"] = hot
rep["consensus_depth_min_in_window"] = min(depths.get(p, 0) for p in consensus)
print(json.dumps(rep, indent=2))