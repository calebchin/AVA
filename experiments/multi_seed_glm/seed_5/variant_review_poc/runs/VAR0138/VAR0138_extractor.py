import sys, collections, statistics
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr14", 22253328, "C", "A"

def profile(fh):
    ref_nms, alt_nms = [], []
    per_base = collections.defaultdict(collections.Counter)  # offset -> base count (around site)
    pos_mismatches_ref = collections.Counter()
    for r in fh.fetch(CHROM, POS - 1, POS):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        if not r.reference_start <= POS - 1 < r.reference_end:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        # offset of site in read
        off = (POS - 1) - r.reference_start
        refpos = r.get_aligned_pairs(with_seq=True)
        base = seq[r.query_position] if r.query_position is not None else None
        b = seq[r.query_position]
        q = qual[r.query_position]
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        if b == REF:
            ref_nms.append(nm)
            # count mismatches per reference position across ref reads (context: local noise)
            for p, refb in refpos:
                if refb is not None and refb.isupper() and p is not None and p is not None:
                    pass
        else:
            alt_nms.append(nm)
    return ref_nms, alt_nms

def base_context(fh, half=3):
    # mismatch rate per read-offset around the site among all reads (context of local error)
    offs = collections.Counter()
    mism = collections.Counter()
    bases_at_site = collections.Counter()
    for r in fh.fetch(CHROM, POS - 1 - half, POS + half):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        pairs = r.get_aligned_pairs(with_seq=True)
        # only reads overlapping site
        if not any(p[1] == POS - 1 for p in pairs):
            continue
        for qp, rp in pairs:
            if rp is None or qp is None:
                continue
            rel = rp - (POS - 1)
            if abs(rel) > half:
                continue
            b = r.query_sequence[qp]
            rb = r.query_qualities[qp]
            if rel == 0:
                bases_at_site[b] += 1
            else:
                offs[rel] += 1
                # reference base unknown from pairs without with_seq... use with_seq
        # recompute with with_seq
    return bases_at_site, offs, mism

def nm_and_mismatch(fh):
    ref_nms, alt_nms = [], []
    ref_mm_hist = collections.Counter()  # offsets of mismatching ref bases among ref-supporting reads
    for r in fh.fetch(CHROM, POS - 11, POS + 10):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        if not (r.reference_start <= POS - 1 < r.reference_end):
            continue
        pairs = r.get_aligned_pairs(with_seq=True)
        site = None
        for qp, rp, rb in pairs:
            if rp == POS - 1:
                site = (qp, rb)
        if site is None:
            continue
        qp, rb = site
        b = r.query_sequence[qp]
        q = r.query_qualities[qp]
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        if b == REF:
            ref_nms.append(nm)
            for p in pairs:
                q2, r2, rb2 = p
                if q2 is not None and r2 is not None and rb2 is not None and rb2.isupper():
                    if r.query_sequence[q2].upper() != rb2:
                        ref_mm_hist[r2 - (POS - 1)] += 1
        else:
            alt_nms.append(nm)
    return ref_nms, alt_nms, ref_mm_hist

for name, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    fh = opener()
    ref_nms, alt_nms, mm = nm_and_mismatch(fh)
    def s(xs):
        xs2 = [x for x in xs if x is not None]
        if not xs2:
            return "n=0"
        return f"n={len(xs2)} mean={statistics.mean(xs2):.2f} med={statistics.median(xs2)}"
    print(f"[{name}] NM ref-reads: {s(ref_nms)}; NM alt-reads: {s(alt_nms)}")
    if mm:
        top = sorted(mm.items(), key=lambda kv: -kv[1])[:5]
        rel = {k: v for k, v in mm.items() if k != 0}
        print(f"[{name}] mismatch offsets among ref reads excl. site (rel pos:count): {sorted(rel.items())}")
    fh.close()