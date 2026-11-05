import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr2", 99761202, "A", "T"

def dump(handle, name):
    print(f"=== {name} reads covering {CHROM}:{POS} ===")
    for r in handle.fetch(CHROM, POS - 1, POS):
        if r.is_secondary or r.is_supplementary:
            continue
        pos = POS - 1  # 0-based ref index
        # map read offset
        off = None
        refpos = r.reference_start
        seq = r.query_sequence
        qual = r.query_qualities
        base = bq = None
        forqp = 0
        ok = True
        rp = r.reference_start
        for typ, length in r.cigartuples or []:
            if typ in (0, 7, 8):  # M/=/X
                if rp <= pos < rp + length:
                    off = forqp + (pos - rp)
                    break
                rp += length
                forqp += length
            elif typ == 4:  # soft clip
                forqp += length
            elif typ == 1:  # ins
                forqp += length
            elif typ == 5 or typ == 2:
                rp += length
        if off is not None and qual is not None and off < len(qual):
            base, bq = seq[off], qual[off]
        dist_l = off
        dist_r = (len(qual) - 1 - off) if off is not None else None
        tag = ""
        if base == ALT:
            tag = " <== ALT"
        print(f"{name} {r.query_name[:22]:24} flag={r.flag:6} start={r.reference_start} end_dist(L/R)={dist_l}/{dist_r} base={base} bq={bq} mq={r.mapping_quality} nm={r.get_tag('NM') if r.has_tag('NM') else '-'} len={r.query_length}{' DUP' if r.is_duplicate else ''}")
    print()

t = open_tumor(); dump(t, "TUMOR")
n = open_normal(); dump(n, "NORMAL")