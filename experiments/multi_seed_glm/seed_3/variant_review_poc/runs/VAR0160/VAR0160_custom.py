"""VAR0160 custom view: ref-read NM baseline, base quality distribution at site,
neighbor context, and per-read detail for all reads overlapping the locus."""
import sys, statistics, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr4", 26774289, "C", "T"
POS0 = POS - 1  # 0-based

def window_stats(handle, label):
    ref_nms, baseq_by_base = [], {"C": [], "A": [], "G": [], "T": []}
    fwd_alt, rev_alt = 0, 0
    alt_reads = []
    for r in handle.fetch(CHROM, POS0, POS0 + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        seq = r.query_sequence
        quals = r.query_qualities
        # position of locus within read (0-based index into aligned query)
        rp = None
        for qpos, rpos in r.get_aligned_pairs(matches_only=True):
            if rpos == POS0:
                rp = qpos
                break
        nm = None
        if r.has_tag("NM"):
            nm = r.get_tag("NM")
        if rp is None:
            baseq_by_base.setdefault("del", []).append(None)
            continue
        b = seq[rp]
        q = quals[rp]
        baseq_by_base.setdefault(b, []).append(q)
        end_dist = min(rp + 1, len(seq) - rp)
        if b == ALT:
            alt_reads.append(dict(strand="+" if not r.is_reverse else "-",
                                  rq=round(r.query_qualities[0], 1) if r.query_qualities else None,
                                  bq=q, mapq=r.mapping_quality, end_dist=end_dist,
                                  nm=nm, name=r.query_name,
                                  start=r.reference_start, pos_in_read=rp, read_len=len(seq)))
        else:
            if nm is not None:
                ref_nms.append(nm)
    print(f"== {label} ==")
    for b in sorted(baseq_by_base):
        qs = [x for x in baseq_by_base[b] if x is not None]
        if qs:
            print(f"  base {b}: n={len(qs)} meanBQ={statistics.mean(qs):.1f} med={statistics.median(qs):.1f}")
    if ref_nms:
        ref_nms.sort()
        print(f"  REF-reads NM: n={len(ref_nms)} mean={statistics.mean(ref_nms):.2f} "
              f"med={statistics.median(ref_nms)} max={max(ref_nms)} "
              f"dist={[''.join(str(x % 10) for x in ref_nms)]}")
    for a in alt_reads:
        print("  ALT read:", json.dumps(a))

with open_tumor() as t:
    window_stats(t, "TUMOR")
with open_normal() as n:
    window_stats(n, "NORMAL")