import sys
from collections import Counter

WROOT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc"
sys.path.insert(0, WROOT + "/scripts")
from bam_access import open_tumor

chrom, pos, ref = "chr9", 2503017, "C"
bam = open_tumor()
# fetch a wider window and build a simple consensus to find reads' mismatches
region = {}
for r in bam.fetch(chrom, pos - 1 - 100, pos - 1 + 100):
    if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
        continue
    strand = "+" if not r.is_reverse else "-"
    refpos = r.get_reference_positions()
    seq = r.query_sequence
    qual = r.query_qualities
    for i, p in enumerate(refpos):
        if p is None or abs((p + 1) - pos) > 60:
            continue
        b = seq[i].upper()
        q = int(qual[i])
        region.setdefault(p + 1, {}).setdefault((strand, b, q >= 20), []).append(r.query_name)

# report mismatch bases at each position by strand and quality bucket
lines = []
for p in sorted(region):
    for (strand, b, hq), names in sorted(region[p].items(), key=lambda x: str(x[0])):
        lines.append(f"{p}\t{strand}\t{b}\t{'HQ' if hq else 'LQ'}\t{len(names)}")
bam.close()
print("pos\tstrand\tbase\tbq_bucket\tnreads")
print("\n".join(lines))