"""Strand + read-position profile of the systematic A-miscalls at rel 0, -2, -3, -6."""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr20", 54594713
P0 = POS - 1

def analyze(sample, bam):
    per_rel = collections.defaultdict(list)  # rel -> list of (base, bq, is_rev, dist_from_end, qname)
    for read in bam.fetch(CHROM, P0 - 150, P0 + 150):
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_qcfail or read.is_duplicate:
            continue
        pairs = list(read.get_aligned_pairs(matches_only=True))
        m = {rpos: q for q, rpos in pairs}
        qlen = read.query_length or len(read.query_sequence or "")
        for rel in (0, -2, -3, -6):
            q = m.get(P0 + rel)
            if q is None or not read.query_sequence:
                continue
            bq = read.query_qualities[q] if read.query_qualities else None
            per_rel[rel].append({"base": read.query_sequence[q].upper(), "bq": bq,
                                 "rev": read.is_reverse,
                                 "from_end": min(q, qlen - 1 - q)})
    summary = {}
    for rel, obs in per_rel.items():
        ref = {0: "G", -2: "T", -3: "G", -6: "G"}[rel]
        mis = [o for o in obs if o["base"] != ref]
        summary[rel] = {
            "n_covering": len(obs),
            "n_fwd": sum(1 for o in obs if not o["rev"]),
            "n_rev": sum(1 for o in obs if o["rev"]),
            "n_mismatch": len(mis),
            "mismatch_by_strand": {"fwd": sum(1 for o in mis if not o["rev"]),
                                    "rev": sum(1 for o in mis if o["rev"])},
            "mismatch_by_bq": sorted(o["bq"] for o in mis),
            "mismatch_from_end": sorted(o["from_end"] for o in mis),
            "rev_reads_mismatch_rate": round(len([o for o in mis if o["rev"]]) /
                                             max(1, sum(1 for o in obs if o["rev"])), 4),
            "fwd_reads_mismatch_rate": round(len([o for o in mis if not o["rev"]]) /
                                             max(1, sum(1 for o in obs if not o["rev"])), 4),
        }
    return summary

for s, opener in (("tumor", open_tumor), ("normal", open_normal)):
    print(f"== {s}")
    for rel, v in analyze(s, opener()).items():
        print(f"   rel {rel}: {v}")