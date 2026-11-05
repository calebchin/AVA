import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

chrom, pos0, W = "chr9", 85626697, 120
win_lo, win_hi = pos0 - W, pos0 + W

def scan(bam, label):
    cols = {}
    alt_names = set()
    for pr in bam.pileup(chrom, win_lo, win_hi, truncate=False, stepper="nofilter", min_base_quality=0):
        p = pr.reference_pos
        if not (win_lo <= p <= win_hi): continue
        c = collections.Counter()
        for pu in pr.pileups:
            a = pu.alignment
            if a.is_secondary or a.is_supplementary or a.is_unmapped or a.is_duplicate: continue
            if pu.is_refskip or pu.is_del: continue
            c[pu.alignment.query_sequence[pu.query_position]] += 1
        cols[p] = c
    return cols

def analyze(bam, label):
    cols = scan(bam, label)
    # alt support at each position (C here) to find neighbor alt signal
    locus_c = cols.get(pos0, {})
    # consensus mismatch sharing among alt reads at the locus
    alts, refs = [], []
    for pr in bam.pileup(chrom, pos0, pos0+1, truncate=True, stepper="nofilter", min_base_quality=0):
        if pr.reference_pos != pos0: continue
        for pu in pr.pileups:
            a = pu.alignment
            if a.is_secondary or a.is_supplementary or a.is_unmapped or a.is_duplicate or pu.is_refskip or pu.is_del: continue
            (alts if pu.alignment.query_sequence[pu.query_position]=="C" else refs).append(a)
    cons = {p: c.most_common(1)[0][0] for p, c in cols.items()}
    shared = collections.Counter()
    nm_by_read = []
    for a in alts:
        for p, q in a.get_aligned_pairs(matches_only=True):
            if p in cons and q.upper() != cons[p].upper():
                shared[p - pos0] += 1
    print(label, "alt reads:", len(alts), "ref reads:", len(refs))
    print(label, "shared-mismatch ref offsets (offset: count over 42 alt reads), top 12:", shared.most_common(12))
    # neighboring non-consensus minor alleles near locus
    near = [(p-pos0, c.most_common()) for p, c in sorted(cols.items()) if abs(p-pos0) <= 40 and len(c) > 1]
    print(label, "positions within +-40 with >1 base:", [(o, dict(c)) for o, c in near][:8])
    return cols

analyze(open_tumor(), "TUMOR")
analyze(open_normal(), "NORMAL")
