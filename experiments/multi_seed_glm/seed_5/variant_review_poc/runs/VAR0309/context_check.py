import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0309")
import VAR0309_bam_access as bam_access
import pysam

POS = 80473016  # 0-based for 1-based 80473017
START, END = 80473010, 80473025  # 1-based window of interest

for name, handle in (("tumor", bam_access.open_tumor()), ("normal", bam_access.open_normal())):

    # per-position base counts over a wider window
    win_lo, win_hi = 80472990, 80473045  # 1-based
    counts = {p: collections.Counter() for p in range(win_lo, win_hi+1)}
    indel_events = []
    nreads = 0
    mism_examples = collections.defaultdict(int)
    for r in handle.fetch("chr11", win_lo-1, win_hi):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue

        nreads += 1
        seq = r.query_sequence
        qual = r.query_qualities
        for pos, base, q in r.get_aligned_pairs(matches_only=True, with_seq=False):
            ref1 = pos + 1
            if win_lo <= ref1 <= win_hi and base is not None:

                counts[ref1][base] += 1

        # indel cigar events overlapping window
        for op, ln in r.cigar:
            pass
        prev_ref = r.reference_start
        for op, ln in r.cigartuples:
            if op in (1, 2):
                if prev_ref+1 <= win_hi and prev_ref >= win_lo-10:
                    indel_events.append((prev_ref+1, "I" if op==1 else "D", ln))

            if op not in (1,):
                prev_ref += ln

    print(f"== {name}  reads spanning window: {nreads} ==")
    print("pos\tA\tC\tG\tT\tN")
    for p in range(win_lo, win_hi+1):

        c = counts[p]
        print(p, c.get('A',0), c.get('C',0), c.get('G',0), c.get('T',0), c.get('N',0), sep='\t')
    if indel_events:
        from collections import Counter
        ic = Counter(indel_events)
        print("indel events near window (top):", ic.most_common(10))
    else:
        print("no indel events overlapping window")
