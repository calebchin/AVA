import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import collections

pos0 = 141756012  # 0-based
handle = open_tumor()
reads = [r for r in handle.fetch("chr8", pos0, pos0+1) if not r.is_secondary and not r.is_supplementary]
alt_meta = []
for r in reads:
    if r.is_duplicate:
        continue
    try:
        q = r.query_qualities[r.query_alignment_start:][pos0 - r.reference_start]
    except Exception:
        continue
    base = r.query_sequence[pos0 - r.reference_start] if (0 <= pos0 - r.reference_start < len(r.query_sequence)) else None
    if base == "T" and q >= 20:
        alt_meta.append({
            "qname": r.query_name,
            "start": r.reference_start,
            "end": r.reference_end,
            "strand": "-" if r.is_reverse else "+",
            "mate_start": r.next_reference_start,
            "read1": r.is_read1,
            "prox_pair": r.is_proper_pair,
        })
print("alt reads:", len(alt_meta))
frag_by_pair = collections.Counter(tuple(sorted([(m["start"], m["read1"], m["strand"]), (m["mate_start"],)])) for m in alt_meta)
mate_pairs_dup = sum(1 for k, v in frag_by_pair.items() if v > 1)
print("alt reads whose fragment contributes >1 alt read (likely overlapping mates):", mate_pairs_dup)
indep_frags = len(set((m["start"] if m["read1"] else m["mate_start"],) for m in alt_meta))
print("alt reads from distinct read1 start positions:", len(set(m["start"] for m in alt_meta)))
# forward-coincidence: alt vs ref read position distribution
ref_dist = []
for r in reads:
    if r.is_duplicate:
        continue
    try:
        base = r.query_sequence[pos0 - r.reference_start]
    except Exception:
        continue
    if base == "C":
        d_ref = pos0 - r.reference_start
        ref_dist.append(min(d_ref, (r.reference_end or 0) - 1 - pos0))
import statistics
print("alt read position dist (min dist to end):")
alt_d = [min(m["start"] and (pos0 - m["start"] or 0), 0) for m in alt_meta]
print("ref min-dist-to-end median:", statistics.median(ref_dist) if ref_dist else None, "n=", len(ref_dist))
# alt strand split and read1/read2 split
print("alt read1/read2:", collections.Counter((m["read1"], m["strand"]) for m in alt_meta))
