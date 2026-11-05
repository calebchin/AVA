import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS, REF, ALT = "chr20", 13889232, "T", "C"  # POS 1-based
pos0 = POS - 1

out = {"custom_context": {}, "alt_read_detail": []}

for name, fh in (("tumor", open_tumor()), ("normal", open_normal())):
    pile = {}
    for col in fh.pileup(CHROM, pos0 - 120, pos0 + 120, truncate=False, stepper="nofilter", min_base_quality=0):
        p = col.reference_pos
        if abs(p - pos0) > 120:
            continue
        cnt = collections.Counter()
        dels = 0
        for r in col.pileups:
            if r.is_refskip or r.is_del:
                dels += 1
                continue
            q = r.alignment.query_sequence[r.query_position] if r.query_position is not None else "N"
            cnt[q] += 1
        pile[p] = {"counts": dict(cnt), "dels": dels}
    out["custom_context"][name] = {str(POS + k): pile.get(pos0 + k) for k in range(-4, 5)}

# per-alt-read detail: mate positions, cigar, full NM + per-base mismatch pattern in a window
fh = open_tumor()
for r in fh.fetch(CHROM, pos0 - 100, pos0 + 100):
    if r.is_secondary or r.is_supplementary or r.is_unmapped:
        continue
    seq = r.query_sequence
    quals = r.query_qualities
    p = r.get_reference_positions(full_length=False)
    # map ref pos -> query idx
    qidx = None
    for i, rp in enumerate(p):
        if rp == pos0:
            qidx = i
    if qidx is None or seq[qidx].upper() != ALT:
        continue
    # count mismatches vs ref in 60bp window (only M/=/X ops contribute)
    mm = []
    for i, rp in enumerate(p):
        if rp is None:
            continue
        if abs(rp - pos0) <= 30 and 0 <= i < len(seq):
            mm.append(f"{rp}:{seq[i]}")
    mismatch_pat = []
    for i, rp in enumerate(p):
        if rp is None:
            continue
        if abs(rp - pos0) <= 30 and 0 <= i < len(seq):
            mismatch_pat.append({"refpos": rp, "obs": seq[i].upper(), "bq": int(quals[i])})
    out["alt_read_detail"].append({
        "qname": r.query_name, "start": r.reference_start, "strand": "-" if r.is_reverse else "+",
        "mate_chr": r.next_reference_name, "mate_pos": r.next_reference_start + 1,
        "cigar": r.cigarstring, "end_dist": min(qidx, r.query_length - 1 - qidx),
        "bq_at_site": int(quals[qidx]), "mapq": r.mapping_quality,
        "mismatch_positions_near": mismatch_pat, "mate_same_locus": r.is_proper_pair and abs((r.next_reference_start) - pos0) < 60,
    })

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0230/evidence_custom.json", "w") as f:
    json.dump(out, f, indent=1, default=str)
print(json.dumps({k: v for k, v in out.items() if k == "alt_read_detail"}, indent=1, default=str)[:6000])
loc = out["custom_context"]["tumor"]
print("TUMOR +-4bp counts:", json.dumps(loc))
print("NORMAL +-4bp counts:", {k: v for k, v in out["custom_context"]["normal"].items() if k == "13889232"})