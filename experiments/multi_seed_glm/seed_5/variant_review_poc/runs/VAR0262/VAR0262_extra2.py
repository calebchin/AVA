import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts')
from bam_access import open_tumor

pos0 = 32742922 - 1
fh = open_tumor()
for read in fh.fetch("chr14", pos0 - 15, pos0 + 15):
    if read.is_duplicate or read.is_secondary or read.is_supplementary or read.is_qcfail:
        continue
    qm = {rp: i for i, rp in enumerate(read.get_reference_positions(full_length=True))}
    Ts = sorted(co - pos0 for co, i in qm.items()
                if read.query_sequence[i] == 'T' and abs(co - pos0) <= 15
                and read.reference_start <= co < read.reference_end)
    # only report reads that are NOT pure-T-reference tracks: check whether read has T at a position where ref is not T
    # ref bases at each offset inferred from majority is unknown here; instead report all T offsets for reads that carry T at offset 0,3,4,9
    hits = [o for o in Ts if o in (0, 3, 4, 9)]
    if hits:
        print("%-1s strand=%s qname=%s start=%d Ts_at=%s bq=%s" % (
            "", "+" if not read.is_reverse else "-",
            read.query_name, read.reference_start, hits,
            [int(read.query_qualities[qm[pos0 + o]]) for o in hits]))