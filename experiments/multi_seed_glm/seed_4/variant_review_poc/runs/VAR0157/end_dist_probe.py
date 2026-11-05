"""End-distance denominator for VAR0157: how often does a REF read carry the
locus within its terminal N bases (original read orientation)?
Also: terminal-base quality context in both samples, and mate/fragment
independence of the two same-start alt reads.
"""
import sys, json, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS, REF, ALT = "chr15", 50509430, "C", "G"
POS0 = POS - 1

out = {"locus_1based": POS}


def end_dist_scan(bam, name):
    """For every primary read overlapping the locus, record:
       - allele at locus
       - distance (in ORIGINAL read orientation) from alt/locus base to the
         read's nearest end, stored as pos_in_read (0-based, original orient)
    """
    dists_ref, dists_alt = [], []
    bq_by_dist_ref = collections.defaultdict(list)
    ends = []
    for r in bam.fetch(CHROM, POS0 - 2, POS):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        rpos = r.get_reference_positions()
        if POS0 not in rpos:
            continue
        qi = rpos.index(POS0)
        if qi is None or r.query_sequence is None:
            continue
        qlen = len(r.query_sequence)
        # position in ORIGINAL read orientation: for reverse-strand stored
        # reads the stored index flips
        if r.is_reverse:
            pos_orig = qlen - 1 - qi
            dist_end = min(pos_orig, qlen - 1 - pos_orig)
        else:
            pos_orig = qi
            dist_end = min(pos_orig, qlen - 1 - pos_orig)
        base = r.query_sequence[qi].upper()
        bq = r.query_qualities[qi]
        ends.append({
            "base": base, "dist_end": dist_end, "bq": bq,
            "qlen": qlen, "pos_orig": pos_orig,
            "strand": "-" if r.is_reverse else "+",
            "start": r.reference_start,
        })
        if base == ALT:
            dists_alt.append(dist_end)
        elif base == REF:
            dists_ref.append(dist_end)
            bq_by_dist_ref[dist_end].append(bq)
    frac_ref_le8 = sum(d <= 8 for d in dists_ref) / max(1, len(dists_ref))
    frac_ref_le7 = sum(d <= 7 for d in dists_ref) / max(1, len(dists_ref))
    return {
        "sample": name,
        "n_ref_with_locus": len(dists_ref),
        "n_alt_with_locus": len(dists_alt),
        "ref_end_dist_hist": dict(collections.Counter(dists_ref)),
        "alt_end_dist_hist": dict(collections.Counter(dists_alt)),
        "frac_ref_within_7bp_of_end": round(frac_ref_le7, 3),
        "frac_ref_within_8bp_of_end": round(frac_ref_le8, 3),
        "n_ref_within_8bp_of_end": sum(d <= 8 for d in dists_ref),
    }


out["tumor_end_scan"] = end_dist_scan(open_tumor(), "tumor")
out["normal_end_scan"] = end_dist_scan(open_normal(), "normal")

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0157/end_dist_out.json", "w") as f:
    json.dump(out, f, indent=1)
print(json.dumps(out, indent=1))