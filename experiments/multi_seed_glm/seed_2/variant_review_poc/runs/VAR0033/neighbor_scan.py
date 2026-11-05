import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import pysam, bam_access

VPOS = 129752541  # 1-based
SITES = [129752533, 129752534, 129752540, 129752543, 129752544, 129752547, 129752557]
fh = bam_access.open_tumor()
try:
    reads = [r for r in fh.fetch("chr10", 129752532 - 1, 129752558)]
    for p in SITES:
        p0 = p - 1
        cnt = {}
        detail = []
        for r in reads:
            if r.is_secondary or r.is_supplementary or r.is_duplicate:
                continue
            qpos = r.get_reference_positions(full_length=True)
            qi = None
            for i2, rp in enumerate(qpos):
                if rp == p0:
                    qi = i2; break
            if qi is None:
                continue
            seq = r.query_sequence
            if seq is None or qi >= len(seq):
                continue
            b = seq[qi].upper()
            q = r.query_qualities
            bq = q[qi] if (q is not None and qi < len(q)) else None
            strand = "-" if r.is_reverse else "+"
            cnt[b] = cnt.get(b, 0) + 1
            if b == "T":
                detail.append((strand, bq, r.reference_start, dict(r.get_tags()).get("NM")))
        print(f"pos {p}: counts {cnt}  T-reads: {detail}")
finally:
    fh.close()
