import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr13", 42710567, "A", "G"  # 1-based
WIN = 10

def summarize(handle, label):
    reads = []
    for r in handle.fetch(CHROM, POS - 1, POS):
        qa = r.query_alignment_sequence
        qual = r.query_qualities
        if not qa or qual is None:
            continue
        rp_full = r.get_reference_positions(full_length=True)
        idx = [i for i, rp in enumerate(rp_full) if rp == POS - 1]
        if not idx:
            continue
        i0 = idx[0]
        base = qa[i0]
        # mismatch burden in window: count aligned positions in window whose
        # read base differs from the most common base at that reference position
        window_mism = 0
        for j, rp in enumerate(rp_full):
            if rp is None or abs(rp - (POS - 1)) > WIN or j >= len(qa) or j >= len(qual):
                continue
            # only compare aligned pairs; store for site-wide consensus
        reads.append({"start": r.reference_start, "strand": "-" if r.is_reverse else "+",
                      "base": base, "bq": int(qual[i0]), "mq": r.mapping_quality,
                      "nm": r.get_tag("NM") if r.has_tag("NM") else None,
                      "end_dist": min(i0 - r.query_alignment_start,
                                     r.query_alignment_end - 1 - i0),
                      "dup": bool(r.is_duplicate), "flag": r.flag,
                      "adj_bases": "".join(qa[j] for j, rp in enumerate(rp_full)
                                           if rp is not None and rp is not None and
                                           abs(rp - (POS - 1)) <= WIN and j < len(qa))})
    # consensus per offset in window, then mismatch count per read
    cons = collections.defaultdict(collections.Counter)
    for rd in reads:
        for k, b in enumerate(rd["adj_bases"]):
            cons[rd["start"]][b]  # placeholder
    return reads

t = summarize(open_tumor(), "tumor")
n = summarize(open_normal(), "normal")

# consensus mismatch computation: build consensus from ref-allele base at each offset
def mismatch_stats(reads):
    # align by offset from POS-1 within window
    bypos = collections.defaultdict(collections.Counter)
    for rd in reads:
        for off, b in enumerate(rd["adj_bases"]):
            off0 = off - WIN  # not exact; recompute using start
        pass
    return None

# simpler: recount with explicit reference offsets
def window_mism(handle, REF_BASE):
    perpos = collections.defaultdict(collections.Counter)
    rows = []
    for r in handle.fetch(CHROM, POS - 1, POS):
        qa = r.query_alignment_sequence
        if not qa:
            continue
        off = r.get_reference_positions(full_length=True)
        for j, rp in enumerate(off):
            if rp is None or abs(rp - (POS - 1)) > WIN or j >= len(qa):
                continue
            perpos[rp][qa[j]] += 1
    mism = []
    for rp, c in sorted(perpos.items()):
        if rp == POS - 1:
            continue  # candidate site
        refB = c.most_common(1)[0][0]
        for r in handle.fetch(CHROM, rp, rp + 1):
            pass
        mism.append((rp + 1, refB, dict(c)))
    return mism

print(json.dumps({"tumor": t, "normal": n}))