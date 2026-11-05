import sys
from collections import defaultdict, Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS0 = "chr22", 23237703 - 1
W = 40

def analyze(handle, label):
    # per-offset consensus and per-base counts from pileup across window
    per_offset = defaultdict(Counter)   # refpos0 -> Counter of bases
    reads_at_site = []
    for r in handle.fetch(CHROM, POS0 - W, POS0 + W + 1):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        if seq is None: continue
        for i, b in enumerate(seq):
            refpos = r.reference_start + i
            if abs(refpos - POS0) <= W:
                per_offset[refpos][b] += 1
        if r.reference_start <= POS0 < (r.reference_end or 0):
            idx = POS0 - r.reference_start
            if idx < len(seq):
                q = qual[idx] if qual is not None else None
                reads_at_site.append((r.query_name, seq[idx], q, r.is_reverse))
    base = per_offset.get(POS0)
    print(f"--- {label} ---")
    if not base: return
    cons = base.most_common(1)[0][0]
    print("reads at site:", len(reads_at_site), "counts:", dict(Counter(b for _,b,_,_ in reads_at_site)))
    site_alt_readers = [n for n,b,q,rev in reads_at_site if b == cons or b == "A"]
    alt_names = set(n for n,b,q,rev in reads_at_site if b == "A")
    ref_names = set(n for n,b,q,rev in reads_at_site if b == cons and b != "A")
    # count secondary mismatches (deviation from consensus, BQ>=30) across window, per read group
    mism_alt = Counter(); mism_ref = Counter()
    for r in handle.fetch(CHROM, POS0 - W, POS0 + W + 1):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped: continue
        seq = r.query_sequence; qual = r.query_qualities
        if seq is None or qual is None: continue
        inwindow = 0
        for i, b in enumerate(seq):
            refpos = r.reference_start + i
            if abs(refpos - POS0) <= W and b != "N":
                maj = per_offset[refpos].most_common(1)[0][0]
                if b != maj and qual[i] >= 30:
                    inwindow += 1
        if r.query_name in alt_names: mism_alt[r.query_name] = inwindow
        elif r.query_name in ref_names: mism_ref[r.query_name] = inwindow
    def stats(c, n):
        if not n: return "n=0"
        vals = sorted(c.values()); import statistics
        return f"n={n} mean={sum(vals)/n:.2f} med={statistics.median(vals)} max={max(vals)}"
    print("alt-read window mismatches (BQ>=30):", stats(mism_alt, len(mism_alt)))
    print("ref-read window mismatches (BQ>=30):", stats(mism_ref, len(mism_ref)))

with open_tumor() as t:
    analyze(t, "TUMOR")
with open_normal() as n:
    analyze(n, "NORMAL")
