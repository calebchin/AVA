import sys, os, collections, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS, REF, ALT = "chr4", 57000000 + 138110 if False else 57138110, "G", "T"
pos0 = POS - 1

def profile(name, bam):
    ref_nms, alt_nms = [], []
    mismatch_positions = collections.Counter()   # positions (0-based) of non-ref bases across all reads
    alt_read_mismatch_pos = collections.Counter()
    base_at = collections.defaultdict(collections.Counter)
    n = 0
    for r in bam.fetch(CHROM, pos0 - 60, pos0 + 60):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        if not (r.reference_start <= pos0 < r.reference_end):
            continue
        n += 1
        seq, qual, pairs = r.query_sequence, r.query_qualities, r.get_aligned_pairs(matches_only=True)
        # bases of this aligned read within +/-60
        other = 0
        for rp, qp in pairs:
            if rp is None: continue
            if abs(rp - pos0) <= 60:
                base_at[rp][seq[qp]] += 1
                if rp == pos0:
                    is_alt = seq[qp] == ALT
                    (alt_read_mismatch_pos if is_alt else collections.Counter())  # noop
                if rp != pos0 and seq[qp].upper() != "N":
                    # count as mismatch relative to this read's column consensus? simpler: track column diversity later
                    pass
        if r.has_tag("NM"):
            nm = r.get_tag("NM")
            qs = [q for rp, q in pairs if rp == pos0]
            b = seq[qs[0]] if qs else None
            if b == ALT:
                alt_nms.append(nm)
            else:
                ref_nms.append(nm)
    # column consensus mismatches nearby
    cols = {}
    for rp in sorted(base_at):
        c = base_at[rp]
        tot = sum(c.values())
        cons, cnt = c.most_common(1)[0]
        noncons = tot - cnt
        cols[rp] = (cons, tot, noncons, dict(c))
    print(f"== {name}: reads={n}")
    if ref_nms:
        print(f"  ref-read NM median={st.median(ref_nms)} mean={st.mean(ref_nms):.2f} max={max(ref_nms)} dist={collections.Counter(ref_nms)}")
    if alt_nms:
        print(f"  alt-read NM dist={collections.Counter(alt_nms)}")
    hot = [(rp, v) for rp, v in cols.items() if v[2] > 0 and rp != pos0]
    # report columns with non-consensus bases (potential nearby variants / misalignment)
    hot.sort(key=lambda x: -x[1][2])
    for rp, (cons, tot, noncons, dist) in hot[:10]:
        print(f"  col {CHROM}:{rp+1} cons={cons} n={tot} noncons={noncons} {dist}")
    # alt reads: where are their other mismatches?
    return

with bam_access.open_tumor() as bt:
    profile("TUMOR", bt)
with bam_access.open_normal() as bn:
    profile("NORMAL", bn)