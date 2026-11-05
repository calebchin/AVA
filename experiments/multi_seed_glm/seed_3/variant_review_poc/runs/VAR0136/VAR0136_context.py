import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access
from collections import Counter

POS = 1363721  # 1-based
POSI = POS - 1  # 0-based
REF = "G"
ALT = "A"

for label, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    nms = []
    base_counts = Counter()
    ctx_mismatch = Counter()
    for r in bam.fetch("chr10", POSI - 60, POSI + 60):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        if r.reference_start > POSI or r.reference_end is None or r.reference_end <= POSI:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        off = POSI - r.reference_start
        if off < 0 or off >= len(seq):
            continue
        b = seq[off]
        base_counts[b] += 1
        nms.append(r.get_tag("NM") if r.has_tag("NM") else -1)
        # per-read mismatch positions relative to reference within +/-30bp for read bases
        try:
            pairs = r.get_aligned_pairs()
        except Exception:
            pairs = []
        for p in pairs:
            if p[0] is None or p[1] is None:
                continue
            if abs(p[1] - POSI) <= 30 and p[1] > POSI - 60:
                rb = r.seq[p[0]]
                if rb != "=" and r.seq[p[0]].lower() != "n":
                    pass
        # simpler: count total mismatches within 30bp using query vs ref via aligned pairs is hard without reference
    print(label, "bases@site:", dict(base_counts), "NM dist:", dict(Counter(nms)))
    bam.close()

# Check reference base and neighbors using the reference via reads: print consensus around site from tumor reads with high BQ
bam = bam_access.open_tumor()
for r in bam.fetch("chr10", POSI - 15, POSI + 15):
    if r.is_unmapped or r.is_secondary or r.is_supplementary:
        continue
    seq = r.seq
    off = POSI - r.reference_start
    if off < 5 or off + 6 > len(seq):
        continue
    print("ctx", r.flag, seq[off-5:off] + "[" + seq[off] + "]" + seq[off+1:off+6])
    break
bam.close()