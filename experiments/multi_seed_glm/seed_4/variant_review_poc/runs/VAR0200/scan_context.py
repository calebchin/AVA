"""Scan +/-300bp of VAR0200 in tumor vs normal: per-position mismatch counts by strand,
to detect a strand-specific single-read mismatch background (artifact signature)."""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import pysam, re
from bam_access import open_tumor, open_normal

CHROM, POS = "chr1", 159049177
P0 = POS - 1
W = 300

def scan(bam, label):
    counts = collections.defaultdict(lambda: collections.defaultdict(lambda: collections.defaultdict(int)))
    # counts[pos0][strand]["altC"/"refT"/...]
    for r in bam.fetch(CHROM, P0 - W, P0 + W):
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        strand = "+" if not r.is_reverse else "-"
        refpos = r.reference_start
        cig = r.cigartuples
        seq = r.query_sequence
        qi = 0
        # walk cigar to build ref->query map
        m = []
        for op, ln in cig:
            if op == 0 or op == 7 or op == 8:  # M/=/X
                for k in range(ln):
                    m.append(qi + k)
                refpos += ln; qi += ln
            elif op == 1:
                qi += ln
            elif op == 2 or op == 3 or op == 4:
                refpos += ln
        for rp, qpos in enumerate(m, start=r.reference_start):
            if P0 - W <= rp <= P0 + W:
                b = seq[qpos]
                counts[rp][strand][b] += 1
    print(f"===== {label}: positions with any non-T read on either strand (window +/-{W}) =====")
    positions_nonref = 0
    for rp in sorted(counts):
        fwd = counts[rp].get("+", {})
        rev = counts[rp].get("-", {})
        nf = sum(fwd.values()); nr = sum(rev.values())
        cf, cr = fwd.get("C", 0), rev.get("C", 0)
        of = sum(v for b, v in fwd.items() if b not in ("C", "T"))
        orr = sum(v for b, v in rev.items() if b not in ("C", "T"))
        if cf or cr or of or orr:
            positions_nonref += 1
            mark = "  <-- VARIANT" if rp == P0 else ""
            print(f"{CHROM}:{rp+1} fwd C={cf}/{nf} other={of} | rev C={cr}/{nr} other={orr}{mark}")
    print(f"[{label}] non-ref positions in window: {positions_nonref}")
    # also C mismatch totals by strand over whole window
    tf = sum(c.get("+", {}).get("C", 0) for c in counts.values())
    tr = sum(c.get("-", {}).get("C", 0) for c in counts.values())
    print(f"[{label}] window totals: fwd C mismatches={tf} rev C mismatches={tr}")
    print()

scan(open_tumor(), "TUMOR")
scan(open_normal(), "NORMAL")