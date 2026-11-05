import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr13", 45114780
p0 = POS - 1

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    print(f"=== {name} ===")
    for r in bam.fetch(CHROM, p0, p0 + 1):
        if r.flag & (4 | 256 | 2048):
            continue
        # map col0 -> 1-based read position of the variant base
        rpos = None
        rp = 0  # 0-based read pos
        rel = p0 - r.reference_start  # offset within the read's reference span
        consumed = 0
        ct = r.cigartuples or []
        for c in ct:
            t, n = c[0], c[1]
            if t in (0, 7, 8):
                if consumed <= rel < consumed + n:
                    rpos = rp + (rel - consumed)
                consumed += n
                rp += n
            elif t == 2:
                if consumed <= rel < consumed + n:
                    break
                consumed += n
            elif t == 3:
                if consumed <= rel < consumed + n:
                    break
                consumed += n
            elif t == 4:
                rp += n
        seq = r.query_sequence
        qual = r.query_qualities
        if rpos is not None and rpos < len(seq):
            base = seq[rpos]
            dist_left = rpos
            dist_right = len(seq) - 1 - rpos
            lo = max(0, rpos - 8)
            hi = min(len(seq), rpos + 9)
            ctx = seq[lo:hi]
            qbase = qual[rpos] if qual is not None else None
            is_alt = base == "C"
            print(
                f"{'ALT' if is_alt else 'ref'} base={base} bq={qbase} MQ={r.mapping_quality} "
                f"strand={'-' if r.is_reverse else '+'} rlen={len(seq)} distL={dist_left} distR={dist_right} "
                f"start={r.reference_start} NM={r.get_tag('NM') if r.has_tag('NM') else 'NA'} "
                f"clipL={ct[0][1] if ct and ct[0][0] == 4 else 0} "
                f"clipR={ct[-1][1] if ct and ct[-1][0] == 4 else 0} "
                f"mateR={r.mate_is_reverse if r.is_paired else 'NA'} ctx={ctx}"
            )
    bam.close()