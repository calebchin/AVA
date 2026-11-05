import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
from collections import Counter

POS_0 = 24926611 - 1
POS = 24926611
CHROM = "chr16"

def mism_positions(r):
    q = r.query_sequence
    refseq = r.get_reference_sequence()
    out = set(); alts = 0
    for i, (b, rb) in enumerate(zip(q, refseq)):
        if rb not in "ACGTacgt":
            continue
        if b.upper() != rb.upper():
            rp = r.reference_start + i + 1
            if rp == POS:
                alts += 1
            else:
                out.add(rp)
    return alts, out

for name in ("TUMOR", "NORMAL"):
    fh = open_tumor() if name == "TUMOR" else open_normal()
    alt_reads, ref_reads = [], []
    for r in fh.fetch(CHROM, POS_0 - 60, POS_0 + 60):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_qcfail or r.is_unmapped:
            continue
        if r.reference_start is None or r.reference_end is None:
            continue
        if not (r.reference_start <= POS_0 < r.reference_end):
            continue
        if r.query_sequence is None:
            continue
        alts, other = mism_positions(r)
        (alt_reads if alts else ref_reads).append(r)
    print(f"== {name} ==  alt={len(alt_reads)} ref={len(ref_reads)}")
    hist = Counter(); bypos = Counter()
    for r in alt_reads:
        _, other = mism_positions(r)
        hist[len(other)] += 1
        for rp in other:
            bypos[rp] += 1
    print("alt-read other-position mismatch histogram:", dict(sorted(hist.items())))
    print("alt-read mismatch positions:", {f"{CHROM}:{p}": c for p, c in sorted(bypos.items())})
    if alt_reads:
        bg = Counter()
        rpos = sorted(bypos)
        for r in ref_reads:
            q = r.query_sequence; refseq = r.get_reference_sequence()
            for p in rpos:
                i = p - 1 - r.reference_start
                if 0 <= i < len(q):
                    ib, rb = q[i].upper(), refseq[i].upper()
                    if rb in "ACGT" and ib not in "ACGT":
                        continue
                    if rb and ib != rb and rb in "ACGT":
                        bg[p] += 1
        print("ref reads mismatching at same positions:", dict(bg))
        starts = Counter((r.reference_start, r.next_reference_start) for r in alt_reads)
        print("alt distinct (start,mate) pairs:", len(starts), "tlen set:", sorted(set(abs(r.template_length) for r in alt_reads)))
        print("alt start range:", min(r.reference_start for r in alt_reads), "-", max(r.reference_start for r in alt_reads))
    fh.close()