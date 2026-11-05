"""Custom neighborhood-context check for VAR0028 (chr7:129657419 A>C), v2.
Single fetch per BAM over a +/-10 bp window, then counts computed locally from
aligned pairs; majority base per position stands in for the reference. Retries on
transient network read failures.
"""
import sys, json, collections, time
WRK = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0028"
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS0 = "chr7", 129657419 - 1
REF, ALT = "A", "C"
HALF = 10

def fetch_reads_retries(bam, tries=6):
    last = None
    for i in range(tries):
        try:
            return [r for r in bam.fetch(CHROM, POS0 - HALF, POS0 + HALF + 1)
                    if not r.is_unmapped and not r.is_secondary and not r.is_supplementary]
        except Exception as e:
            last = e
            print(f"fetch retry {i+1}: {e}", file=sys.stderr)
            time.sleep(3)
    raise last

def window_counts(reads):
    counts = {p: collections.Counter() for p in range(POS0 - HALF, POS0 + HALF + 1)}
    for r in reads:
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp in counts:
                q = r.query_qualities
                if q is not None and q[qp] < 20:
                    counts[rp]["lowBQ:" + r.query_sequence[qp]] += 1
                else:
                    counts[rp][r.query_sequence[qp]] += 1
    out = {}
    for p in sorted(counts):
        c = counts[p]
        total = sum(v for k, v in c.items() if isinstance(k, str) and len(k) == 1)
        maj = max(((v, k) for k, v in c.items() if len(k) == 1), default=None)
        nonmaj = {k: v for k, v in c.items() if k != maj}
        out[p + 1] = {"total": total, "majority": maj,
                      "nonmajority": {k: v for k, v in nonmaj.items() if v}}
    return out

def alt_read_detail(reads):
    dets = []
    for r in reads:
        idx = None
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp == POS0:
                idx = qp
                break
        if idx is None or r.query_sequence[idx] != ALT:
            continue
        dets.append({
            "name": r.query_name,
            "strand": "-" if r.is_reverse else "+",
            "mate_reverse": r.mate_is_reverse,
            "proper_pair": r.is_proper_pair,
            "tlen": r.template_length,
            "start1": r.reference_start + 1,
            "mate_start": r.next_reference_start + 1,
            "cigar": r.cigarstring,
        })
    return dets

tum, nor = open_tumor(), open_normal()
tr = fetch_reads_retries(tum)
nr = fetch_reads_retries(nor)
res = {
    "window_half_bp": HALF,
    "tumor_reads_in_window": len(tr),
    "normal_reads_in_window": len(nr),
    "tumor_window_counts": window_counts(tr),
    "normal_window_counts": window_counts(nr),
    "tumor_alt_reads_detail": alt_read_detail(tr),
    "normal_alt_reads_detail": alt_read_detail(nr),
}
with open(WRK + "/VAR0028_context_check.json", "w") as f:
    json.dump(res, f, indent=2)
print(json.dumps(res, indent=2))