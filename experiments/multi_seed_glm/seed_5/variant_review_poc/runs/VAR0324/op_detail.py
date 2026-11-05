import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
chrom, pos0 = "chr9", 85626697
LOCI = [pos0]
for bam, label in ((open_tumor(), "TUMOR"), (open_normal(), "NORMAL")):
    detail = collections.Counter()
    mid = collections.Counter()
    for pr in bam.pileup(chrom, pos0, pos0+1, truncate=True, stepper="nofilter", min_base_quality=0):
        if pr.reference_pos != pos0: continue
        for pu in pr.pileups:
            a = pu.alignment
            if a.is_secondary or a.is_supplementary or a.is_unmapped or a.is_duplicate or pu.is_del: continue
            base = pu.alignment.query_sequence[pu.query_position]
            for n, op in a.cigartuples:
                if op != 0:
                    # ref position where this op occurs
                    detail[(base, op, n)] += 1
                    # if op not I/S, record ref coordinate
            # find middle-op ref coord: walk cigar, report non-M ops with ref coord
            p = a.reference_start
            for n, op in a.cigartuples:
                if op != 0 and op != 4:
                    mid[(base, op, n, a.reference_start, p)] += 1
                if op in (0,2,3): p += n
    print(label, "(base, op, len) counts:", detail.most_common(8))
    for k, v in mid.most_common(8):
        print("   base=%s op=%d len=%d readstart=%d oprefpos=%d n=%d" % (k[0], k[1], k[2], k[3], k[4], v))
