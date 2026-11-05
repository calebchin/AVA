import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

POS = 12700623  # 1-based
REF = 'G'
ALT = 'T'

for sample in ('tumor', 'normal'):
    handle = open_tumor() if sample == 'tumor' else open_normal()
    print(f'===== {sample} =====')
    n_alt = 0
    n_other = {}
    for read in handle.fetch('chr1', POS - 1, POS):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        seq = read.query_sequence
        qual = read.query_qualities
        pos0 = POS - 1
        base = None
        bq = None
        for qpos, rpos in read.get_aligned_pairs(matches_only=True):
            if rpos == pos0:
                base = seq[qpos]
                bq = qual[qpos]
                break
        if base is None:
            continue
        b = base.upper()
        if b == ALT:
            n_alt += 1
            mism = []
            for qpos, rpos, refb in read.get_aligned_pairs(with_seq=True):
                if qpos is None or rpos is None:
                    continue
                if refb is not None and read.query_sequence[qpos].upper() != refb.upper():
                    mism.append((rpos + 1, refb.upper(), read.query_sequence[qpos].upper(), qual[qpos]))
            nm = read.get_tag('NM') if read.has_tag('NM') else None
            print('ALT read', 'qname', read.query_name, 'span', read.reference_start, read.reference_end,
                  'qlen', read.query_length, 'strand', '-' if read.is_reverse else '+',
                  'mq', read.mapping_quality, 'NM', nm, 'dup', read.is_duplicate, 'mate', read.next_reference_start)
            print('   mismatches(pos,ref->base,bq):', mism)
            print('   seq around:', seq[max(0, qpos-10):qpos+10] if False else '')
        elif b != REF:
            n_other[b] = n_other.get(b, 0) + 1
    print('summary: alt reads =', n_alt, 'other bases =', n_other)
    handle.close()