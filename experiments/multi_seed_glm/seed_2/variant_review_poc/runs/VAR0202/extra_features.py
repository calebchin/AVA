import sys, statistics, math
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr19", 14419592, "G", "T"

def collect(f):
    rows = []
    for r in f.fetch(CHROM, POS - 1, POS):
        if r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq = r.query_sequence
        qua = r.query_qualities
        if seq is None:
            continue
        piles = r.get_aligned_pairs(matches_only=True)
        base = None
        bq = None
        for read_pos, ref_pos in piles:
            if ref_pos == POS - 1:
                base = seq[read_pos].upper()
                bq = qua[read_pos] if qua else None
                break
        if base is None:
            continue
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        # read-end distance
        read_len = len(seq)
        d_left = (POSP := POS - 1)
        ref_pos_list = [rp for _, rp in piles]
        mindist = min(min(p for _, p in r.get_aligned_pairs(matches_only=True, with_seq=False) if p is not None) is None and 0 or min([rp for _, rp in piles if rp is not None] or [0]) and 0 or 0 for _ in [0])
        # simpler: distance from this base to nearest read end via ref span
        ref_start = r.reference_start
        ref_end = r.reference_end
        dist_end = min(POS - 1 - ref_start, ref_end - POS if ref_end else None)
        read_dist = None
        if ref_end:
            # approximate read position
            idx = [rp for _, rp in piles].index(POS - 1)
            read_dist = min(idx, read_len - 1 - idx)
        rows.append(dict(base=base, bq=bq, mapq=r.mapping_quality, nm=nm,
                         strand="-" if r.is_reverse else "+",
                         ref_start=ref_start, ref_end=ref_end,
                         dist=read_dist, mate_dist=dist_end,
                         softclip=r.query_alignment_end - r.query_alignment_start and (read_len - (r.query_alignment_end)) if False else None))
    return rows

tum = collect(open_tumor())
nor = collect(open_normal())

def summarize(rows, tag):
    alt = [x for x in rows if x["base"] == ALT]
    ref = [x for x in rows if x["base"] == REF]
    oth = [x for x in rows if x["base"] not in (REF, ALT)]
    def med(vals):
        vals = [v for v in vals if v is not None]
        return statistics.median(vals) if vals else None
    print(f"== {tag} ==")
    print("ref base:", len(ref), "alt:", len(alt), "other:", [x["base"] for x in oth])
    print("REF strand f/r:", sum(1 for x in ref if x['strand']=='+'), sum(1 for x in ref if x['strand']=='-'))
    print("REF NM median/max:", med([x["nm"] for x in ref]), max([x["nm"] for x in ref if x["nm"] is not None] or [0]))
    print("ALT NM per-read:", [x["nm"] for x in alt])
    print("ALT strand:", [x["strand"] for x in alt])
    print("ALT dist-to-read-end:", [x["dist"] for x in alt])
    print("ALT dist-to-read-end REV-strand:", [x["dist"] for x in alt if x["strand"]=="-"])
    print("REF dist-to-read-end median/min/max:", med([x["dist"] for x in ref]), min([x["dist"] for x in ref] or [0]), max([x["dist"] for x in ref] or [0]))
    print("ALT starts:", sorted(set(x["ref_start"] for x in alt)), "REF n_starts:", len(set(x["ref_start"] for x in ref)))
    print("ALT other bases seen:", sorted(set(x["base"] for x in oth)))

summarize(tum, "TUMOR")
summarize(nor, "NORMAL")

# context bases: what do ref reads' neighbors look like — check flanking base quality context
# also check the "other" base in tumor pileup position and lowBQ ref reads