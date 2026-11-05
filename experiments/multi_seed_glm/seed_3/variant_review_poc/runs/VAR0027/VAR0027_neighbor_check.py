import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

chrom, pos1 = "chr14", 52812075
pos0 = pos1 - 1

def sample_scan(bam, label):
    # mismatch profile within +/-100bp: per-offset counts of non-ref-consensus bases
    win = 100
    counts = collections.Counter()   # offset -> Counter(base)
    depth = collections.Counter()
    for col in bam.pileup(chrom, pos0 - win, pos0 + win, stepper="nofilter",
                          min_baseq=0, min_mapq=0, max_depth=100000):
        refpos = col.reference_pos
        d = 0
        bases = collections.Counter()
        for pr in col.pileups:
            if pr.alignment.is_duplicate or pr.alignment.is_secondary or pr.alignment.is_supplementary or pr.alignment.is_unmapped:
                continue
            if pr.query_position is None:
                continue
            b = pr.alignment.query_sequence[pr.query_position]
            bases[b] += 1
            d += 1
        depth[refpos] = d
        counts[refpos] = bases
    # print positions where a non-majority base has count>=2 (candidate noise spots)
    events = []
    for refpos in sorted(counts):
        off = refpos - pos0
        if abs(off) > 60: continue
        b = counts[refpos]
        tot = sum(b.values())
        if tot == 0: continue
        top, ctop = b.most_common(1)[0]
        for base, c in b.items():
            if base != top and c >= 2:
                events.append((off, base, c, tot, round(c/tot,3)))
    print(label, "non-majority>=2 events (offset, base, count, depth, frac):")
    for e in events:
        print("   ", e)

bt = bam_access.open_tumor()
bn = bam_access.open_normal()
sample_scan(bt, "TUMOR")
sample_scan(bn, "NORMAL")
