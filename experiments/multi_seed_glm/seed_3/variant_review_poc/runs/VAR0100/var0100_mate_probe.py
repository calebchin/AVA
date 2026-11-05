import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor
import pysam
R0 = 4764291  # 0-based

def qbase(read):
    for q, r in read.get_aligned_pairs(matches_only=True):
        if r == R0:
            s = read.query_sequence
            if s is None or q >= len(s):
                return None, None
            qual = read.query_qualities
            return s[q].upper(), (int(qual[q]) if qual is not None and q < len(qual) else None)
    return None, None

f = open_tumor()
cohort = {"alt":0,"ref":0}
lines=[]
for read in f.fetch("chr16", R0, R0+1):
    if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
        continue
    b, bq = qbase(read)
    if b is None:
        continue
    is_alt = (b == "G")
    mate_span = False
    if not read.mate_is_unmapped and read.next_reference_start is not None:
        # approximate: assume mate length 150 unless trimmed; treat overlap if mate start within [R0-150, R0]
        mate_span = (read.next_reference_start <= R0) and (read.next_reference_start + 150) >= R0+1
    if read.query_alignment_end == R0+1 and not read.is_reverse:
        cohort["alt" if is_alt else "ref"] += 1
    lines.append("%s b=%s bq=%s strand=%s rstart=%d rend=%d qlen=%d mate_start=%s mate_overlap_guess=%s" % (
        "ALT" if is_alt else "ref", b, bq, "+" if not read.is_reverse else "-",
        read.reference_start, read.reference_end, read.query_alignment_length,
        read.next_reference_start, mate_span))
f.close()
for l in sorted(lines):
    print(l)
print("FORWARD reads ending exactly at ref coordinate 4764298: alt=%d ref=%d" % (cohort["alt"], cohort["ref"]))
