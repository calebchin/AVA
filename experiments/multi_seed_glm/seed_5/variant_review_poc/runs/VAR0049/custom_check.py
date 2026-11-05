"""Custom check VAR0049 v2: consensus-based mismatch context within +/-30bp of chr3:176852891.
Builds consensus at each window position from aligned reads, then counts per-read deviations
(what an IGV reviewer sees as background mismatches). Also prints alt read positions."""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr3", 176852891  # 1-based
POS0 = POS - 1
WIN = 30

def check(fh, name):
    print(f"--- {name} ---")
    b = fh
    cols = {}  # pos0 -> [(readname, base, qual)]
    alts, refs = [], []
    for r in b.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped:
            continue
        if r.is_duplicate:
            continue
        seq, quals = r.query_sequence, r.query_qualities
        tgtbase = None
        for (qp, rp) in r.get_aligned_pairs():
            if rp is None or qp is None:
                continue
            if rp == POS0:
                tgtbase = seq[qp].upper()
            if POS0 - WIN <= rp <= POS0 + WIN and rp != POS0:
                cols.setdefault(rp, []).append((r.query_name, seq[qp].upper(), quals[qp]))
        if tgtbase == "T":
            alts.append((r.query_name, r.reference_start, r.query_length,
                         "+" if not r.is_reverse else "-",
                         tgtbase != POS0 and None))
        elif tgtbase == "C":
            refs.append(r.query_name)
    # consensus per column
    cons = {}
    for rp, vals in cols.items():
        c = collections.Counter(v[1] for v in vals).most_common()
        cons[rp] = c[0][0] if c and c[0][1] >= 3 else None
    # per-read mismatches vs consensus in window
    mmhist = collections.Counter()
    for r in b.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped:
            continue
        seq = r.query_sequence
        n = 0
        for (qp, rp) in r.get_aligned_pairs():
            if rp is None or qp is None or rp not in cons or cons[rp] is None:
                continue
            if seq[qp].upper() != cons[rp]:
                n += 1
        mmhist[n] += 1
    print("mismatches-vs-consensus per read (window +/-30bp):", sorted(mmhist.items()))
    print("alt reads at target:", len(alts), " distinct starts:", len({a[1] for a in alts}))
    for a in sorted(set(alts)):
        print("  alt start=%d len=%d strand=%s" % (a[1], a[2], a[3]))

check(open_tumor(), "TUMOR")
check(open_normal(), "NORMAL")