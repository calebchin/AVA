import sys, json, math
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr1", 199636528, "A", "G"
idx = POS - 1

def pileup(handle, tag):
    base_q = {}
    mism_extra = {}  # per-read NM minus the site itself
    other_info = {}
    alt_details = []
    for r in handle.fetch(CHROM, POS - 1, POS):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        seq = r.query_sequence
        quals = r.query_qualities
        if seq is None:
            continue
        # find query offset via reference positions
        pos_seen = None
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp == idx:
                pos_seen = qp
                break
        if pos_seen is None:
            continue
        b = seq[pos_seen].upper()
        q = quals[pos_seen] if quals is not None else None
        base_q.setdefault(b, []).append(q)
        if b == ALT:
            alt_details.append({
                "strand": "-" if r.is_reverse else "+",
                "bq": q, "mapq": r.mapping_quality,
                "ref_start": r.reference_start,
                "start_pos": r.query_alignment_start,
                "nm": r.get_tag("NM") if r.has_tag("NM") else None,
                "mate_start": r.next_reference_start,
                "fragment": r.get_forward_sequence() is not None,
            })
    # the 'other' base at the site in normal
    others = {b: [x for x in qs] for b, qs in base_q.items() if b not in (REF, ALT)}
    return base_q, others, alt_details

def binom_p(k, n, p):
    # two-sided-ish: probability of getting >= k successes under error rate p
    from math import comb
    tail = sum(comb(n, i) * (p ** i) * ((1 - p) ** (n - i)) for i in range(k, n + 1))
    return tail

et, on, at = pileup(open_tumor(), "tumor")
en, onn, an = pileup(open_normal(), "normal")
print("TUMOR base counts:", {b: len(v) for b, v in et.items()}, "other detail:", {b: v for b, v in on.items()})
print("NORMAL base counts:", {b: len(v) for b, v in en.items()}, "other detail:", {b: v for b, v in onn.items()})
print("NORMAL alt details:", json.dumps(an))
print("TUMOR alt start positions:", sorted(d["ref_start"] for d in at))
# error-rate check: typical rate ~0.001 per base; BQ 42 -> ~ 1e-4.2
for p in (0.001, 0.0001):
    print(f"tumor {at and len(at)} alt of depth 75, P(>=k | p={p}) =",
          binom_p(len(at), 75, p))
out = {
    "tumor_base_counts": {b: len(v) for b, v in et.items()},
    "normal_base_counts": {b: len(v) for b, v in en.items()},
    "normal_other_bases": {b: v for b, v in onn.items()},
    "tumor_other_bases": {b: v for b, v in on.items()},
    "normal_alt_details": an,
}
with open("extra_features.json", "w") as f:
    json.dump(out, f, indent=2, default=str)
print("wrote extra_features.json")