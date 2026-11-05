import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts')
from bam_access import open_tumor

POS = 4764292
TGT = POS - 1
END = 4764299


def base_at(r, tgt):
    for q, p in r.get_aligned_pairs(matches_only=False):
        if p == tgt and q is not None:
            return q
    return None


def main():
    f = open_tumor()
    reads = [r for r in f.fetch('chr16', TGT, TGT + 1) if not r.is_secondary and not r.is_supplementary]
    grp = [r for r in reads if r.reference_start + r.query_alignment_length == END]
    print(f'reads ending at {END}: {len(grp)}')
    for r in grp:
        b = base_at(r, TGT)
        base = r.query_sequence[b] if b is not None else 'DEL'
        bq = r.query_qualities[b] if b is not None else None
        q = None
        tail = []
        for p in range(END - 15, END + 15):
            qq = base_at(r, p) if r.reference_start <= p else None
            if qq is None:
                tail.append('-')
            else:
                tail.append(f"{r.query_sequence[qq]}")
        print(f"{r.query_name[:26]} flag={r.flag} start={r.reference_start+1} qlen={r.query_length} mq={r.mapping_quality} targetBase={base} bq={bq}")
        print('   tail bases 4764285..4764313:', ''.join(tail))
    f.close()


if __name__ == '__main__':
    main()