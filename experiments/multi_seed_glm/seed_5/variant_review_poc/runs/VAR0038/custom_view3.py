import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr8", 112935314
POS0 = POS1 - 1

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

def mism_positions(aln):
    return [rp for rp, qp in walk(aln)
            if abs(rp - POS0) <= 150 and rp != POS0 and aln.query_sequence[qp].upper() != "G"]

# NOTE: can't fetch the true reference base from BAM alone; instead find positions where
# alt-read bases differ from the consensus of ref reads at that position.

def profile(bam, label):
    reads = []
    for r in bam.fetch(CHROM, POS0 - 160, POS1 + 160):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped or r.is_qcfail:
            continue
        reads.append(r)
    # build consensus per position from all reads
    col = collections.defaultdict(collections.Counter)
    base_at_pos = {}
    alt_reads, ref_reads = [], []
    for r in reads:
        for rp, qp in walk(r):
            col[rp][r.query_sequence[qp].upper()] += 1
        # classify by variant base
        vb = None
        for rp, qp in walk(r):
            if rp == POS0:
                vb = r.query_sequence[qp].upper()
                break
        if vb is None:
            continue
        (alt_reads if vb == "A" else ref_reads).append(r)
    alt_mm = collections.Counter(); ref_mm = collections.Counter()
    alt_mm_by_read = []
    for r in alt_reads:
        pos = mism_vs_consensus(r, col)
        alt_mm.update(pos); alt_mm_by_read.append(sorted(pos))
    for r in ref_reads:
        pos = mism_vs_consensus(r, col, exclude_common=True)
        ref_mm.update(pos)
    print(f"--- {label} ---")
    print("n alt reads:", len(alt_reads), "n ref reads:", len(ref_reads))
    print("ALT-read recurring mismatch positions (count>=3):")
    for p, c in alt_mm.most_common(10):
        print(f"   pos {p} (offset {p-POS0:+d}): {c}")
    print("per-alt-read extra mismatch positions:")
    for lst in alt_mm_by_read[:20]:
        print("   ", lst)
    print("REF-read recurring mismatch positions (count>=3):")
    for p, c in ref_mm.most_common(10):
        print(f"   pos {p} (offset {p-POS0:+d}): {c}")

def mism_vs_consensus(r, col, exclude_common=False, min_support=10):
    out = []
    cov = len([1 for _ in ()])  # placeholder
    for rp, qp in walk(r):
        if abs(rp - POS0) > 150:
            continue
        c = col[rp]
        total = sum(c.values())
        if total < min_support:
            continue
        base = r.query_sequence[qp].upper()
        cons, consn = c.most_common(1)[0]
        if consn / total < 0.85:
            continue  # polymorphic/ambiguous column, skip
        if base != cons:
            if exclude_common and rp == POS0:
                continue
            out.append(rp)
    return out

bt = bam_access.open_tumor()
bn = bam_access.open_normal()
profile(bt, "tumor")
profile(bn, "normal")
