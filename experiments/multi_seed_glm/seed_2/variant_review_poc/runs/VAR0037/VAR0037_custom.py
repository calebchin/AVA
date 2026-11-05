import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr5", 40356704, "T", "C"
out = {}

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    h = opener()
    # single one-pass pileup over a +/-5bp window: per-column consensus + alt-read info
    win = {}
    alt_rows = []
    for c in h.pileup(CHROM, POS-6, POS+5, stepper="nofilter", truncate=True, min_baseq=0, min_mq=0):
        pos = c.reference_pos + 1
        cc = {}
        metas = []
        for p in c.pileups:
            if p.is_refskip or p.is_del:
                continue
            qo = p.query_position
            if qo is None:
                continue
            r = p.alignment
            b = r.query_sequence[qo]
            cc[b] = cc.get(b, 0) + 1
            if pos == POS and b == ALT:
                metas.append(p)
        if cc:
            win[pos] = {"consensus": max(cc, key=cc.get), "n": sum(cc.values()), "counts": cc}
        if pos == POS:
            cons = win.get(pos, {}).get("consensus", ALT)
            for p in metas:
                r = p.alignment
                # count disagreements with consensus within this read across the window: use read-aligned pairs
                dups = 0
                for qp in r.get_aligned_pairs(True) or []:
                    pass
                alt_rows.append({"qname": r.query_name,
                                 "strand": "+" if not r.is_reverse else "-",
                                 "tlen": r.template_length,
                                 "mate_pos": r.next_reference_start,
                                 "is_dup": bool(r.is_duplicate),
                                 "cigar": r.cigarstring,
                                 "mapq": r.mapping_quality,
                                 "end_dist": (r.reference_end - POS) if (r.reference_end and POS < r.reference_end) else (POS - r.reference_start + 1) if r.reference_start else None}) 
    out[name] = {"window": win, "alt_reads": alt_rows,
                 "alt_distinct_mate_starts": sorted({a["mate_pos"] for a in alt_rows})}
    h.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0037/custom_features.json", "w") as f:
    json.dump(out, f, indent=2, default=str)

for name in ("tumor", "normal"):
    d = out[name]
    print("==", name, "==")
    for pos in sorted(d["window"]):
        w = d["window"][pos]
        print(f"  {pos}: cons={w['consensus']} n={w['n']} counts={w['counts']}")
    print("  alt_reads:", len(d["alt_reads"]), "distinct_mate_starts:", len(d["alt_distinct_mate_starts"]), d["alt_distinct_mate_starts"])
    for a in d["alt_reads"]:
        print("   ", a)
