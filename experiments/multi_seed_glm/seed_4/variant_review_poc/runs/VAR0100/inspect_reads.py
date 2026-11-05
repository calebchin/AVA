import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

POS = 4764292          # 1-based
TGT = POS - 1          # 0-based reference index


def base_of(r):
    """Return (query_index, base, bq) at the target reference position, or None."""
    for q, p in r.get_aligned_pairs(matches_only=False):
        if p == TGT and q is not None:
            return q, r.query_sequence[q], r.query_qualities[q]
    return None


def main():
    for name, openf in (('TUMOR', open_tumor), ('NORMAL', open_normal)):
        f = openf()
        print(f'=== {name} reads overlapping {POS}')
        reads = list(f.fetch('chr16', TGT, TGT + 1))
        print(f'overlapping records: {len(reads)}')
        alts = []
        refs = 0
        for r in reads:
            if r.is_unmapped:
                continue
            b = base_of(r)
            idx = r.get_reference_positions(full_length=False)
            # position of base within the *aligned* portion, and distance to read end
            if b is None:
                print(f"{r.query_name[:34]} flag={r.flag} NOBASE start={r.reference_start} mq={r.mapping_quality}")
                continue
            q, base, bq = b
            # distance from this base to the nearest end of the full read
            d_end = min(q, r.query_length - 1 - q)
            d_end_pair = min(q, r.query_length - 1 - q)  # same for now
            info = (base, bq, r)
            if base == 'G':
                alts.append((r, q, bq))
            else:
                refs += 1
        print(f'summary: refs+other={refs} alts={len(alts)}')
        f.close()
    return 0


if __name__ == '__main__':
    main()