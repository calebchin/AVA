import sys
from collections import defaultdict, Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor

CHROM, POS0 = "chr22", 23237703 - 1
W = 40
per_offset = defaultdict(Counter)
site_bases = Counter()
site_alt_names = set(); site_ref_names = set()
with open_tumor() as t:
    for r in t.fetch(CHROM, POS0 - W, POS0 + W + 1):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped: continue
        seq = r.query_sequence; qual = r.query_qualities
        if seq is None: continue
        for i, b in enumerate(seq):
            refpos = r.reference_start + i
            if abs(refpos - POS0) <= W: per_offset[refpos][b] += 1
        if r.reference_start <= POS0 < (r.reference_end or 0):
            idx = POS0 - r.reference_start
            b = seq[idx]
            (site_alt_names if b == "A" else site_ref_names).add(r.query_name)
extras_alt = Counter(); extras_off = Counter()
with open_tumor() as t:
    for r in t.fetch(CHROM, POS0 - W, POS0 + W + 1):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped: continue
        if r.query_name not in site_alt_names: continue
        seq = r.query_sequence; qual = r.query_qualities
        if seq is None or qual is None: continue
        for i, b in enumerate(seq):
            refpos = r.reference_start + i
            if abs(refpos - POS0) <= W and refpos != POS0 and b != "N":
                maj = per_offset[refpos].most_common(1)[0][0]
                if b != maj and qual[i] >= 30:
                    extras_alt[r.query_name] += 1
                    extras_off[(refpos - POS0, b, r.is_reverse)] += 1
print("alt reads with extra high-quality mismatches (excl site):", sum(1 for v in extras_alt.values() if v > 0), "of", len(extras_alt))
print("max extra mismatches in any alt read:", max(extras_alt.values()) if extras_alt else 0)
print("extra mismatch offsets:", dict(extras_off))
