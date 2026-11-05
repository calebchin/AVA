"""Custom extra checks for VAR0202 chr19:14419592 G>T.
Adds: ref-read NM distribution, alt-vs-ref comparison on matched strands,
homopolymer/local context composition, read-position distribution of alt bases
vs the same position on ref reads on the same strand."""
import sys, os
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import pysam
from collections import Counter
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr19", 14419592, "G", "T"
PIDX = POS - 1

def reads(fh):
    for r in fh.fetch(CHROM, PIDX, POS):
        if r.mapping_quality == 0 or r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        if r.is_unmapped:
            continue
        yield r

def base_at(r):
    seq = r.query_sequence
    qual = r.query_qualities
    for qp, rp in r.get_aligned_pairs(matches_only=False):
        if rp == PIDX and qp is not None:
            try:
                q = qual[qp]
            except Exception:
                q = None
            return seq[qp], q
    return None, None

tum = open_tumor()
alt_rows, ref_rows = [], []
for r in reads(tum):
    b, q = base_at(r)
    if b is None:
        continue
    nm = r.get_tag("NM") if r.has_tag("NM") else None
    s = 1 if not r.is_reverse else -1
    dist_l, dist_r = r.query_alignment_start, len(r.query_sequence) - r.query_alignment_end
    aed = min(r.query_alignment_end - r.query_alignment_start, min(abs(qp - r.query_alignment_start) for qp,_ in r.get_aligned_pairs(matches_only=True) if qp is not None))
    row = dict(lead=r.query_sequence[r.query_alignment_start:r.query_alignment_start+3], base=b, bq=q, strand="+" if s>0 else "-", NM=nm,
               clip_l=r.query_alignment_start, clip_r=len(r.query_sequence)-r.query_alignment_end,
               readlen=len(r.query_sequence), start=r.reference_start, dist_to_align_end=len(r.query_sequence)-r.query_alignment_end)
    (alt_rows if b == ALT else ref_rows).append(row)

print("ALT rows:")
for row in alt_rows: print(" ", row)
print("\nREF NM distribution:", Counter(x["NM"] for x in ref_rows if x["NM"] is not None))
print("REF clip>3 count:", sum(1 for x in ref_rows if x["clip_l"]>3 or x["clip_r"]>3), "/", len(ref_rows))
print("REF base dist:", Counter(x["base"] for x in ref_rows))

# Local sequence context around the site from the reference via reads? Use reference-free check:
# fraction of T at adjacent positions among all reads (error-prone base pattern check)
adj = Counter()
for r in reads(tum):
    seq = r.query_sequence
    for qp, rp in r.get_aligned_pairs(matches_only=True):
        if rp is not None and PIDX-2 <= rp <= PIDX+2 and qp is not None:
            adj[(rp-PIDX, seq[qp])] += 1
print("\nBase calls at offsets -2..+2 (tumor, all primary reads):")
for off in (-2,-1,0,1,2):
    tot = sum(v for (o,b),v in adj.items() if o==off)
    print(f"  offset {off:+d}: ", {b: v for (o,b),v in sorted(adj.items()) if o==off}, f"(n={tot})")

# Normal reads at offsets too (does the normal also show spur T's? already 0, but confirm)
nor = open_normal()
nb = Counter()
for r in reads(nor):
    b, q = base_at(r)
    if b: nb[b] += 1
print("\nNormal bases at site:", dict(nb), "n =", sum(nb.values()))