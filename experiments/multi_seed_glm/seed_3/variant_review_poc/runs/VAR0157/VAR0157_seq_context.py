"""VAR0157 second custom pass: sequence context of alt reads and local consensus."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, IDX0 = "chr15", 50509430 - 1
ALT_QNAMES = {
    "K00139:315:HKKFGBBXX:1:1209:28983:38446",
    "K00139:315:HKKFGBBXX:7:2217:30039:4235",
    "K00139:315:HKKFGBBXX:3:1117:15392:4850",
}

t = open_tumor()

# Build a reference consensus over 50509400-50509480 from high-quality ref reads (nm=0)
loci_pos = range(50509400 - 1, 50509470)
base_counts = {p: {} for p in loci_pos}
for r in t.fetch(CHROM, IDX0 - 150, IDX0 + 150):
    if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
        continue
    for qpos, rpos in r.get_aligned_pairs(matches_only=True):
        if rpos in base_counts:
            b = r.query_sequence[qpos]
            bq = r.query_qualities[qpos]
            if bq >= 30:
                base_counts[rpos][b] = base_counts[rpos].get(b, 0) + 1

consensus = []
for p in sorted(base_counts):
    c = base_counts[p]
    if not c:
        continue
    top = sorted(c.items(), key=lambda x: -x[1])
    consensus.append((p + 1, top[0][0], top[0][1], top[1] if len(top) > 1 else None))
refseq = "".join(x[1] for x in consensus if 50509410 <= x[0] <= 50509470)
print("consensus 50509410-50509470:")
print(refseq)
# mark variant location
off = 50509430 - 50509410
print("            " + " " * off + "^ (50509430)")

# Non-consensus events in window +/-35bp
print("\nall non-top-base events in window (bq>=20):")
for p in sorted(base_counts):
    c = base_counts[p]
    tot = sum(c.values())
    if tot < 10:
        continue
    top = sorted(c.items(), key=lambda x: -x[1])[0]
    for b, n in c.items():
        if b != top[0] and n >= 2:
            print(f"  pos {p+1}: {b} x{n}/{tot} (top {top[0]} x{top[1]})")

# Alt read raw sequences
print("\nalt read sequences (reference orientation):")
for r in t.fetch(CHROM, IDX0 - 100, IDX0 + 100):
    if r.query_name not in ALT_QNAMES:
        continue
    if r.is_secondary or r.is_supplementary:
        continue
    seq = r.query_sequence
    qual = "".join(chr(33 + q) for q in r.query_qualities)
    pairs = list(r.get_aligned_pairs(matches_only=True))
    vq = [(q, p) for q, p in pairs if p == IDX0][0]
    print(f"\n {r.query_name} strand={'-' if r.is_reverse else '+'} start={r.reference_start} len={len(seq)} mapq={r.mapping_quality} nm={r.get_tag('NM')}")
    print("  var at query pos", vq[0], "of", len(seq), " | dist to query END in read-orientation:", max(vq[0], len(seq) - 1 - vq[0]))
    print("  seq:", seq)
    print("  qual:", qual)
    print("  head12:", seq[:12], " tail12:", seq[-12:])