import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts')
import bam_access
chrom='chr12'; pos1=115906968; pos0=pos1-1
for name, bam in (('TUMOR', bam_access.open_tumor()), ('NORMAL', bam_access.open_normal())):
    print('='*20, name)
    for col in bam.pileup(chrom, pos0, pos0+1, truncate=True, stepper='nofilter', max_depth=1000000, min_base_quality=0):
        print('depth', col.n)
        for pr in col.pileups:
            aln = pr.alignment
            if pr.is_del or pr.is_refskip: continue
            q = aln.query_sequence[pr.query_position]
            qpos = pr.query_position
            rlen = aln.query_length
            nm = aln.get_tag('NM') if aln.has_tag('NM') else None
            ins = aln.template_length
            bq = aln.query_qualities[qpos] if aln.query_qualities else None
            print(f"{aln.query_name[:26]:26s} base={q} qpos={qpos:3d}/{rlen:3d} frac={qpos/max(rlen,1):.2f} s={'+' if not aln.is_reverse else '-'} MQ={aln.mapping_quality} bq={bq} dup={aln.is_duplicate} NM={nm} start={aln.reference_start} TLEN={ins} prop={aln.is_proper_pair}")
        break
