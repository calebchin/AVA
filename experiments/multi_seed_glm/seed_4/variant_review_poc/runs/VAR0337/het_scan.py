import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access
CHROM, POS1 = "chr10", 66126573
POS0 = POS1 - 1
FL = 200
for name, bam in (("TUMOR", bam_access.open_tumor()), ("NORMAL", bam_access.open_normal())):
    het = 0; tot = 0; depths = []
    for col in bam.pileup(CHROM, POS0-FL, POS0+FL, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=True):
        c = collections.Counter(); mq0=0
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail: continue
            qp = pr.query_position
            if qp is None: continue
            c[aln.query_sequence[qp].upper()] += 1
            if int(aln.mapping_quality)==0: mq0 += 1
        tot += 1; depths.append(sum(c.values()))
        if sum(c.values()) >= 10 and len(c) >= 2 and min(sum(c.values())-max(c.values()), max(c.values()))/sum(c.values()) >= 0.25:
            het += 1
            r = col.reference_pos + 1
            if abs(r - POS1) <= 15:
                print(f"{name} het-like pos {r}: {dict(c)}")
    print(f"{name}: columns={tot} het_like_cols={het} mean_depth={sum(depths)/len(depths):.1f} depth_at_site={[d for p,d in zip(range(2*FL),depths) if True][FL]}")
