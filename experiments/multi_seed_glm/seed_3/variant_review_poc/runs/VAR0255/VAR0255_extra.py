import sys, statistics
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr7", 151467026, "G", "A"
P0 = POS - 1  # 0-based

for name, f in (("tumor", open_tumor()), ("normal", open_normal())):
    alt_reads, ref_reads = [], []
    for r in f.fetch(CHROM, P0 - 1, P0 + 2):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped:
            continue
        qpos = r.query_alignment_start + (P0 - r.reference_start)
        # map ref pos -> query index via pairs
        idx = None
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp == P0:
                idx = qp
                break
        if idx is None:
            continue
        base = r.query_sequence[idx]
        if r.is_reverse:
            base = base.translate(str.maketrans("ACGT", "TGCA"))  # complement to ref orientation
        rec = {"strand": "-" if r.is_reverse else "+", "base": base,
               "end_dist": min(idx, r.query_length - 1 - idx), "nm": r.get_tag("NM") if r.has_tag("NM") else None}
        # damage check: C->T mismatches on the read molecule (C in read coords)
        seq, quals = r.query_sequence, r.query_alignment_qualities
        ct_mm = gt_mm = 0
        aln = [p for p in r.get_aligned_pairs(matches_only=True)]
        for qp, rp in aln:
            if rp == P0 or rp is None:
                continue
            b = seq[qp]
            refb = f.get_reference_sequence() if False else None
            if b == "C" and 0 < qp < len(seq) - 1:
                # need ref base at rp; fetch from reference via alignment—use MD tag
                pass
        (alt_reads if base == ALT else ref_reads).append(rec)
    for label, group in (("alt", alt_reads), ("ref", ref_reads)):
        n = len(group)
        fwd = sum(1 for x in group if x["strand"] == "+")
        eds = [x["end_dist"] for x in group] or [0]
        print(f"{name} {label}: n={n} fwd={fwd} rev={n-fwd} end_dist med={statistics.median(eds)}"
              f" frac<=30={sum(1 for e in eds if e<=30)/max(1,n):.2f}")
    for x in alt_reads:
        print(f"  alt read strand={x['strand']} end_dist={x['end_dist']} nm={x['nm']} base={x['base']}")