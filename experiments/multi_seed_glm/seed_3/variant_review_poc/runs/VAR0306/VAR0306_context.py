import sys, collections
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

CHROM, POS = 'chr15', 29835375
W = 30

def pileup(fname, handle):
    print(f'=== {fname} ===')
    indel_notes = []
    for col in handle.pileup(CHROM, POS - W - 1, POS + W, stepper='samtools',
                             min_base_quality=0, ignore_orphans=False,
                             truncate=False, max_depth=500):
        refpos = col.reference_pos + 1
        c = collections.Counter(s.upper() for s in col.get_query_sequences())
        dom = c.most_common(1)[0]
        flag = ' <-- VARIANT' if refpos == POS else ''
        print(f'{refpos}\tdepth={col.nsegments}\tdom={dom}\t{c}{flag}')
        if POS - 3 <= refpos <= POS + 2:
            for r in col.pileups:
                try:
                    if r.indel or (r.is_del and r.is_refskip):
                        indel_notes.append((col.reference_pos + 1, r.indel))
                except Exception:
                    pass
    print('indels near variant:', indel_notes[:20])

t = open_tumor(); n = open_normal()
pileup('TUMOR', t)
pileup('NORMAL', n)
