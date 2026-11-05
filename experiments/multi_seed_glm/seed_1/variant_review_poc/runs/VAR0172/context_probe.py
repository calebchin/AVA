"""Context probe: reconstruct local reference by consensus and profile mismatch
systematicity across +/-100bp around the VAR0172 locus."""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr20", 54594713
P0 = POS - 1
W = 100

def analyze(sample, bam):
    # per-position base counts (only reads covering the whole window aligned without indels crossing)
    pos_counts = collections.defaultdict(collections.Counter)  # rel -> Counter[(base,bqbin)]
    n_reads = 0
    for read in bam.fetch(CHROM, P0 - W, P0 + W):
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_qcfail or read.is_duplicate:
            continue
        pairs = list(read.get_aligned_pairs(matches_only=True))
        cov = {rpos: (read.query_sequence[q].upper(), (read.query_qualities[q] if read.query_qualities else None)) for q, rpos in pairs}
        n_reads += 1
        for rpos, (b, bq) in cov.items():
            pos_counts[rpos - P0][b] += 1
    consensus = {}
    for rel in sorted(pos_counts):
        counts = pos_counts[rel]
        tot = sum(counts.values())
        cons, n = counts.most_common(1)[0]
        consensus[rel] = (cons, tot, round(n / tot, 3))
    ctx = "".join(consensus.get(r, ("N",))[0] for r in range(-20, 21))
    # mismatch profile: positions where >1% of reads disagree with consensus
    profiles = {}
    for rel in range(-W, W + 1):
        counts = pos_counts.get(rel)
        if not counts:
            continue
        cons = consensus[rel][0]
        tot = sum(counts.values())
        mis = {b: n for b, n in counts.items() if b != cons}
        if mis and tot and (sum(mis.values()) / tot) > 0.005:
            detail = {}
            for b, n in mis.items():
                detail[b] = n
            profiles[rel] = {"ref": cons, "tot": tot, "mismatches": detail}
    return {"n_reads_full_window": n_reads, "consensus_ctx_m20_p20": ctx,
            "consensus_at_-6_-3_-2_0": {r: consensus.get(r) for r in (-6, -3, -2, -1, 0)},
            "systematic_mismatch_positions": {str(r): v for r, v in sorted(profiles.items(), key=lambda kv: abs(int(kv[0])))}}

out = {"tumor": analyze("tumor", open_tumor()), "normal": analyze("normal", open_normal())}
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0172/context_probe.json", "w") as f:
    json.dump(out, f, indent=1)
for s in ("tumor", "normal"):
    r = out[s]
    print(f"== {s} n_reads_full_window={r['n_reads_full_window']}")
    print("   consensus ctx [-20,+20]:", r["consensus_ctx_m20_p20"])
    print("   consensus:", r["consensus_at_-6_-3_-2_0"])
    print("   systematic mismatch positions (rel: ref->base:n):")
    for rel, v in r["systematic_mismatch_positions"].items():
        print(f"      {rel}: ref={v['ref']} tot={v['tot']} mism={v['mismatches']}")