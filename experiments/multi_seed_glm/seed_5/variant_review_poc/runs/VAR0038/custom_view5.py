import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM = "chr8"
POS0 = 112935313  # variant 1-based 112935314

def walk(aln):
    rp = aln.reference_start; qp = 0
    for op, ln in aln.cigartuples:
        if op in (0, 7, 8):
            for _ in range(ln):
                yield rp, qp; rp += 1; qp += 1
        elif op in (2, 3):
            rp += ln
        elif op == 4:
            qp += ln
        else:
            rp += ln

def columns(bam, label, lo, hi):
    col = collections.defaultdict(collections.Counter)
    cov = collections.Counter()
    indels = collections.Counter()
    for r in bam.fetch(CHROM, lo, hi):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped or r.is_qcfail:
            continue
        if r.reference_end is None: continue
        prev_op = None
        for op, ln in r.cigartuples:
            if op in (1,): indels[("I", ln)] += 1
            if op in (2,): indels[("D", ln)] += 1
        for rp, qp in walk(r):
            col[rp][r.query_sequence[qp].upper()] += 1
            cov[rp] += 1
    print(f"--- {label} columns {lo}-{hi} ---")
    for p in range(lo, hi):
        c = dict(col[p])
        base = POS0 + 1 == p and "(variant)" or ""
        print(f"  {p} {base}: cov={cov[p]} {c}")
    print("  indels in window:", dict(indels))

def hap_check(bam, label):
    """For reads overlapping variant: base at 312 (POS0-2), 313, 314."""
    combos = collections.Counter()
    for r in bam.fetch(CHROM, POS0-60, POS0+60):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped or r.is_qcfail:
            continue
        if r.reference_end is None: continue
        b = {}
        for rp, qp in walk(r):
            if rp in (POS0-2, POS0-1, POS0):
                b[rp] = r.query_sequence[qp].upper()
        if POS0 in b:
            combos[(b.get(POS0-2,'?'), b.get(POS0-1,'?'), b[POS0])] += 1
    print(f"--- {label} (base@312, base@313, base@variant314) ---")
    for k, v in combos.most_common():
        print("   ", k, v)

bt = bam_access.open_tumor()
bn = bam_access.open_normal()
columns(bt, "tumor", POS0-15, POS0+16)
columns(bn, "normal", POS0-15, POS0+16)
hap_check(bt, "tumor")
hap_check(bn, "normal")
