import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr22", 48775459
POS0 = POS1 - 1

bt = bam_access.open_tumor()

def mismatch_positions(r):
    """positions (1-based ref) where read base differs from ref; return list of (refpos, read base)."""
    out = []
    for qp, rp in r.get_aligned_pairs():
        if rp is None or qp is None:
            continue
        if rp < POS0 - 200 or rp > POS0 + 200:
            continue
        out.append((rp, r.query_sequence[qp]))
    return out

# We need reference bases; use pysam's ref via bam_handle.get_reference_sequence if available
def ref_base(bam, refpos0):
    try:
        return bam.get_reference_sequence(CHROM, refpos0, refpos0 + 1).upper()
    except Exception:
        return None

rows = []
for r in bt.fetch(CHROM, POS0 - 200, POS0 + 200):
    if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
        continue
    n = r.get_tag("NM") if r.has_tag("NM") else 0
    if n < 10:
        continue
    # find all mismatched ref positions (read base != reference)
    mms = []
    for qp, rp in r.get_aligned_pairs():
        if rp is None or qp is None:
            continue
        if rp < POS0 - 200 or rp > POS0 + 200:
            continue
        rb = ref_base(bt, rp)
        if rb and r.query_sequence[qp].upper() != rb:
            mms.append((rp + 1, r.query_sequence[qp].upper(), rb))
    rows.append({
        "start": r.reference_start + 1,
        "strand": "-" if r.is_reverse else "+",
        "nm": n,
        "base_at_site": r.query_sequence[
            next((qp for qp, rp in r.get_aligned_pairs() if rp == POS0 and qp is not None), -1)
        ] if any(rp == POS0 and qp is not None for qp, rp in r.get_aligned_pairs()) else None,
        "n_mm_near": len(mms),
        "mms": mms[:40],
    })

print(json.dumps({"n_highNM_reads": len(rows)}, indent=2))
# summarize: which ref positions are mismatched most often
from collections import Counter
posc = Counter()
for row in rows:
    for rp, rb, refb in row["mms"]:
        posc[(rp, rb, refb)] += 1
print("most common mismatch cells (refpos, readbase, refbase, count):")
for k, v in posc.most_common(20):
    print(k, v)
print("sample of first 3 high-NM reads:")
print(json.dumps(rows[:3], indent=2)[:3000])