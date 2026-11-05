import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

chrom, pos1 = "chr12", 3563112
p0 = pos1 - 1
bt = bam_access.open_tumor()

alt_rows, ref_rows = [], []
for r in bt.fetch(chrom, p0, pos1):
    if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped: continue
    idx = None
    for qp, rp in r.get_aligned_pairs(matches_only=True):
        if rp == p0: idx = qp
    if idx is None: continue
    seq = r.query_sequence
    b = seq[idx]
    window_down = seq[max(0,idx-5):idx]
    window_up = seq[idx+1:idx+6]
    row = (r.reference_start, '-' if r.is_reverse else '+', b, r.query_qualities[idx],
           window_down, window_up, r.infer_query_length())
    (alt_rows if b == 'A' else ref_rows).append(row)

print("ALT reads (start,strand,siteB,BQ,[-5..-1],[+1..+5],len):")
for x in alt_rows: print(x)
print("\nREF read contexts (first 12):")
for x in ref_rows[:12]: print(x)
print("\nREF counts at site:", len(ref_rows), " ALT:", len(alt_rows))
