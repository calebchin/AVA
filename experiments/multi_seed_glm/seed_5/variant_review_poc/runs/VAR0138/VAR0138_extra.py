import sys, collections, statistics
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr14", 22253328, "C", "A"

def walk(fh, name):
    ref_mm, alt_mm = collections.Counter(), collections.Counter()
    alt_detail = []
    ref_indel = alt_indel = 0
    alt_mmq_hist = collections.Counter()
    alt_qhist = collections.Counter()
    for r in fh.fetch(CHROM, POS - 120, POS + 120):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        if not (r.reference_start <= POS - 1 < r.reference_end):
            continue
        pairs = r.get_aligned_pairs(with_seq=True)
        site = None
        has_indel = any(p[1] is None for p in pairs) or any(p[0] is None for p in pairs)
        for qp, rp, rb in pairs:
            if rp == POS - 1:
                site = (qp, rb)
        if site is None:
            continue
        qp, rb = site
        b = r.query_sequence[qp]
        q = r.query_qualities[qp]
        nm = r.get_tag("NM") if r.has_tag("NM") else 0
        is_alt = (b.upper() == ALT)
        if has_indel:
            if is_alt:
                alt_indel += 1
            else:
                ref_indel += 1
        # count mismatches outside the site, with offsets and qualities
        extras = []
        for q2, r2, rb2 in pairs:
            if q2 is None or r2 is None or rb2 is None:
                continue
            rb2u = rb2.upper() if isinstance(rb2, str) else rb2
            qb = r.query_sequence[q2].upper()
            if qb != rb2u and r2 != POS - 1:
                extras.append((r2 - (POS - 1), r.query_qualities[q2], qb, rb2u))
        if is_alt:
            alt_mm.update(o for o, *_ in extras)
            alt_mmq_hist[nm] += 1
            alt_detail.append((r.query_name, "+" if not r.is_reverse else "-", nm, q,
                               [(o, qq, qb, rb) for o, qq, qb, rb in extras][:6],
                               r.reference_start, r.cigarstring if r.cigarstring else "?"))
        else:
            ref_mm.update(o for o, *_ in extras)
    def top(c, label):
        print(f"[{name}] {label}: {dict(sorted(c.items()))}")
    top(ref_mm, "ref-read mismatch offsets (rel to site)")
    top(alt_mm, "alt-read extra-mismatch offsets (rel to site)")
    print(f"[{name}] ref reads with indels: {ref_indel}, alt reads with indels: {alt_indel}")
    print(f"[{name}] alt-read NM histogram: {dict(sorted(alt_mmq_hist.items()))}")
    for d in alt_detail:
        print(f"[{name}] alt: {d[0]} str={d[1]} NM={d[2]} siteBQ={d[3]} extras(off,BQ,read,ref)={d[4]} start={d[5]} cigar={d[6][:60]}")

fh = open_tumor(); walk(fh, "TUMOR"); fh.close()
fh = open_normal(); walk(fh, "NORMAL"); fh.close()