import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM = "chr3"
POS0 = 18745244 - 1  # 0-based
WIN = 30

def collect(bam, label):
    print(f"===== {label} =====")
    fwd_A = rev_A = fwd_ref = rev_ref = other = 0
    alts = []
    for r in bam.fetch(CHROM, POS0 - 1, POS0 + 2):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        if seq is None:
            continue
        # find reference-index of POS0
        pairs = r.get_aligned_pairs(matches_only=False)
        base = None; bq = None; d_from_end = None
        qpos_map = {p[1]: p[0] for p in pairs if p[1] is not None and p[0] is not None}
        if POS0 in qpos_map:
            qp = qpos_map[POS0]
            base = seq[qp]
            bq = int(qual[qp]) if qp < len(qual) else None
            qlen = len(seq)
            d_from_end = min(qp, qlen - 1 - qp)
        # count only aligned (M/=/X) base
        if base is not None:
            s = "-" if r.is_reverse else "+"
            if base == "A":
                alts.append(dict(name=r.query_name, strand=s, bq=bq, dfe=d_from_end,
                                 mapq=r.mapping_quality, nm=r.get_tag("NM") if r.has_tag("NM") else None,
                                 start=r.reference_start, cigar=r.cigarstring, qpos=qp, qlen=qlen))
                if s == "+": fwd_A += 1
                else: rev_A += 1
            elif base == "C":
                if s == "+": fwd_ref += 1
                else: rev_ref += 1
            else:
                other += 1
    print(f"fwd A={fwd_A} rev A={rev_A} fwd C={fwd_ref} rev C={rev_ref} other={other}")
    for a in alts:
        print("ALT read:", a)

    # alt reads: neighboring mismatches within +/-10 bp of locus
    print("--- neighborhood of alt reads (mismatches within +/-10bp) ---")
    names = {a["name"] for a in alts}
    for r in bam.fetch(CHROM, POS0 - WIN, POS0 + WIN):
        if r.query_name not in names or r.is_secondary or r.is_supplementary:
            continue
        ref = r.get_reference_sequence()
        seq = r.query_sequence; qual = r.query_qualities
        mm = []
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if abs(rp - POS0) <= 10:
                qb = seq[qp]
                rb = ref[qp].upper() if qp < len(ref) else "?"
                if qb.upper() != rb:
                    mm.append((rp + 1, rb, qb, int(qual[qp])))
        print(r.query_name, "strand", "-" if r.is_reverse else "+", "start", r.reference_start,
              "locus_mm:", mm)

t = open_tumor()
collect(t, "TUMOR")
n = open_normal()
collect(n, "NORMAL")