"""VAR0249 second pass: quantify end-distance and quality-tail context for ALL
tumor/normal reads at the locus, plus BQ of the neighboring aligned bases on alt reads."""
import sys, json, statistics
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, ALT = "chr9", 131328480, "G"
out = {}
for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    reads = [r for r in bam.fetch(CHROM, POS - 1, POS)
             if not (r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary)]
    rows = []
    for r in reads:
        rp = r.get_reference_positions()
        if (POS - 1) not in rp:
            continue
        idx = rp.index(POS - 1)
        L = r.query_length
        off_end = L - 1 - idx   # bases from the variant to the stored-orientation 3' end
        off_start = idx
        b = r.query_sequence[idx]
        rows.append(dict(base=b, off_end=off_end, off_start=off_start, L=L,
                         mapq=r.mapping_quality, nm=r.get_tag("NM") if r.has_tag("NM") else None))
    # end-distance distribution split by base
    for b in ("A", "G", "C", "T"):
        sel = [x for x in rows if x["base"] == b]
        sel8 = [x for x in sel if x["off_end"] <= 8]
        sel8s = [x for x in sel if x["off_start"] <= 8]
        if sel:
            print(f"{name} {b}: n={len(sel)} off_end_median={statistics.median([x['off_end'] for x in sel])} "
                  f"frac_le8={len(sel8)}/{len(sel)} off_start_le8={len(sel8s)}/{len(sel)} "
                  f"starts={sorted(x['off_end'] for x in sel)[:60]}")
    # BQ tail on alt reads: qualities at idx and idx-1..idx-5
    for r in reads:
        rp = r.get_reference_positions()
        if (POS - 1) not in rp or r.query_sequence[rp.index(POS - 1)] != ALT:
            continue
        idx = rp.index(POS - 1)
        q = r.query_qualities
        tail = [int(q[idx - k]) for k in range(0, min(6, idx + 1))]
        print(f"{name} althead qnames tailBQ(POS..POS-5)={tail} readlen={r.query_length}")
    # ref-read NM distribution
    nms = [r.get_tag("NM") if r.has_tag("NM") else None for r in reads
           if r.query_sequence[r.get_reference_positions().index(POS - 1)] != ALT
           if (POS - 1) in r.get_reference_positions()]
    from collections import Counter
    print(f"{name} ref-read NM dist: {Counter([x for x in nms if x is not None])}")
    bam.close()