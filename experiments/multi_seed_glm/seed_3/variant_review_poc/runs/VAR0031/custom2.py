import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
from collections import Counter

CHROM, POS = "chr2", 73231719

for bam, label in ((open_tumor(), "TUMOR"), (open_normal(), "NORMAL")):
    print("==", label, "==")
    bqs_at_site = []
    lens = []
    for r in bam.fetch(CHROM, POS, POS+1):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped or not r.query_sequence:
            continue
        for qpos, rpos in r.get_aligned_pairs():
            if rpos == POS:
                b = r.query_sequence[qpos]
                bq = r.query_qualities[qpos]
                bqs_at_site.append((b, bq, r.mapq, len(r.query_sequence), r.cigarstring, r.reference_start, '-' if r.is_reverse else '+'))
                break
    print("site reads (base,bq,mq,readlen,cigar,start,strand):")
    for x in sorted(bqs_at_site, key=lambda z: z[0]):
        print("  ", x)
    print("read length dist:", dict(sorted(Counter(x[3] for x in bqs_at_site).items())))
    # context sequence around site from majority of reads
    bases_ctx = []
    for r in bam.fetch(CHROM, POS-10, POS+11):
        if r.is_secondary or r.is_duplicate or r.is_unmatched or r.is_unmapped: pass
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped or not r.query_sequence:
            continue
        ctx = []
        ok = True
        for p in range(POS-10, POS+11):
            pair = [qp for qp, rp in r.get_aligned_pairs() if rp == p]
            if not pair:
                ok = False; break
            ctx.append(r.query_sequence[pair[0]])
        if ok:
            bases_ctx.append(''.join(ctx))
    print("window -10..+10 consensus:", Counter(bases_ctx).most_common(2))
    bam.close()
