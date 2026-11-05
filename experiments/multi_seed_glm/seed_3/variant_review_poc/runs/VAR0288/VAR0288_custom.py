import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS, REF, ALT = "chr2", 7329172, "C", "T"
p0 = POS - 1  # 0-based

tf = open_tumor()
nf = open_normal()

def show_reads(af, name):
    print(f"== {name} reads overlapping {CHROM}:{POS} {REF}>{ALT} ==")
    for r in af.fetch(CHROM, POS - 1, POS):
        if r.is_unmapped:
            continue
        rp = None
        for qpos, refp in r.get_aligned_pairs():
            if refp == p0:
                rp = qpos
                break
        flag = ("F" if r.is_reverse == False else "R")
        base = r.query_sequence[rp] if rp is not None else "?"
        bq = r.query_qualities[rp] if rp is not None else -1
        if base is not None and base != REF:
            # context 6bp on each side (query coords)
            s, e = r.query_sequence, r.query_qualities
            lo, hi = max(0, rp - 6), min(len(s), rp + 7)
            ctx = s[lo:hi]
            cq = list(e[lo:hi])
            # mismatch profile along read
            nmm = r.get_tag("NM") if r.has_tag("NM") else None
            print(f"{name} alt-read start={r.reference_start} end={r.reference_end} strand={flag} "
                  f"mapq={r.mapping_quality} base={base} bq={bq} nm={nmm} cigar={r.cigarstring} "
                  f"qpos={rp} readlen={len(s)} dist_to_end_left={rp} dist_to_end_right={len(s)-1-rp}")
            print(f"   ctx6={ctx} ctxq={cq} matesupp={r.is_supplementary}/{r.is_secondary} dup={r.is_duplicate}")

    # neighborhood other-base counts (error context) ±15bp
    print(f"== {name} neighborhood other-base counts (pos: [A,C,G,T] other-count) ==")
    for pos in range(POS - 15, POS + 16):
        counts = {"A": 0, "C": 0, "G": 0, "T": 0}
        tot = 0
        refhere = None
        for pr in af.pileup(CHROM, pos - 1, pos, truncate=True, stepper="nofilter", max_depth=500):
            for prd in pr.pileups:
                if prd.is_del or prd.is_refskip:
                    continue
                b = prd.alignment.query_sequence[prd.query_position]
                if b in counts and not prd.alignment.is_secondary and not prd.alignment.is_supplementary:
                    counts[b] += 1
            tot = sum(counts.values())
        pr = counts[REF] if pos == POS else None
        oth = {k: v for k, v in counts.items() if k != REF and v > 0}
        print(f"  {pos}: ref={REF if pos==POS else '?'} tot={tot} counts={counts} other={oth}")

show_reads(tf, "TUMOR")
print()
show_reads(nf, "NORMAL")