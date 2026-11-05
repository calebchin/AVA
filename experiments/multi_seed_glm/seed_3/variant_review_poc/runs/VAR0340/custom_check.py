"""Custom context check for VAR0340 (chr2:70857554 A>T).
Copied logic on top of the shared bam_access helper (extractor left untouched).
Goal: verify that flanking positions in TUMOR are otherwise well-aligned with
reference support, and get the local sequence context around the locus."""
import sys, os
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam, collections

POS = 70857554  # 1-based
CHROM = "chr2"

for name, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    bam = opener()
    # reference base context from the alignment's embedded reference
    ref_seq = None
    try:
        ref_seq = bam.get_reference_sequence
    except AttributeError:
        pass
    print("=" * 20, name, "=" * 20)
    # per-position base counts over +/-15bp window
    win = collections.defaultdict(collections.Counter)
    for r in bam.fetch(CHROM, POS - 16, POS + 15):
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if abs(rp - (POS - 1)) <= 15:
                b = r.query_sequence[qp]
                win[rp + 1][b.upper()] += 1
    lo, hi = POS - 15, POS + 15
    for p in range(hi, lo - 1, -1):
        c = win.get(p, {})
        tot = sum(c.values())
        star = " <<< CANDIDATE" if p == POS else ""
        print(f"pos {p}: tot={tot} " + " ".join(f"{b}:{n}" for b, n in sorted(c.items())) + star)
    bam.close()