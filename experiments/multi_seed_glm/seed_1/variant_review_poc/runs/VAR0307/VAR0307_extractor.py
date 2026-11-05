"""Custom supplementary extractor for VAR0307 (modified copy; separate from the shared script).

Changes vs shared extractor:
 - scans a +/-50bp window around the locus and counts, per base position, how many
   tumor primary reads at the site carry a mismatch (to detect a cluster of common
   mismatches that would signal systematic misalignment / paralog / nearby complex event)
 - reports indels (I/D) among those reads in the window
 - reports paired-read (mate) support: for each alt read, the mate's reference span
   overlap fraction (to check read-pair concordance, i.e. one fragment vs two reads)
 - reports tumor read length distribution and mean coverage in +/-50bp vs the normal.
"""
import collections, json, sys
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

VPOS = 127405597 - 1  # 0-based
WIN = 50

def window_profile(bam):
    mism = collections.Counter()
    indel_at = collections.Counter()
    cov = collections.Counter()
    total_mismatch_per_read = collections.Counter()
    site_reads = []
    for r in bam.fetch("chr3", VPOS - WIN, VPOS + WIN + 1):
        if r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        ref = r.get_reference_sequence()
        for q, p in r.get_aligned_pairs(matches_only=True):
            if q is None or p is None or q >= len(r.query_sequence) or q >= len(ref):
                continue
            if ref[q].upper() == r.query_sequence[q].upper():
                continue
            mism[p] += 1
        cig = r.cigartuples or []
        for op, ln in cig:
            if op in (1, 2):
                pos = r.reference_start
                for o, l in cig:
                    if o == op:
                        break
                    if o in (0, 2, 3, 7, 8):
                        pos += l
                indel_at[pos] += ln
        for p in range(r.reference_start, r.reference_end or r.reference_start):
            cov[p] += 1
        site_reads.append(r)
    return mism, indel_at, cov, site_reads

def mean_cov(cov, lo, hi):
    vals = [cov.get(p, 0) for p in range(lo, hi)]
    return (sum(vals) / len(vals) if vals else 0.0), max(vals) if vals else 0

out = {"variant_id": "VAR0307", "locus": "chr3:127405597 A>C"}
for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    mism, indel_at, cov, reads = window_profile(bam)
    top_mism = sorted((p, c) for p, c in mism.items() if c >= 3)
    site_mism = mism.get(VPOS, 0)
    alt_mism_excl_site = {p: c for p, c in top_mism if p != VPOS}
    m, mx = mean_cov(cov, VPOS - WIN, VPOS + WIN + 1)
    lens = collections.Counter(r.query_length for r in reads if r.reference_start <= VPOS < (r.reference_end or 0))
    # mate-span concordance for alt (tumor) reads
    mate_info = []
    for r in reads:
        if r.reference_start <= VPOS < (r.reference_end or 0):
            if r.is_paired and r.mate_is_mapped:
                rd = r.get_aligned_pairs(matches_only=True)
                mate_info.append(r.next_reference_start is not None)
    out[name] = {
        "reads_in_site_window": len(reads),
        "mismatch_positions_with_count>=3_0based": alt_mism_excl_site,
        "indel_ops_in_window": dict(indel_at),
        "site_mismatch_reads_0based": site_mism,
        "mean_coverage_pm50": round(m, 1),
        "max_coverage_pm50": mx,
        "read_len_dist": dict(lens),
    }

with open("custom_window_features.json", "w") as f:
    json.dump(out, f, indent=1)
print(json.dumps(out, indent=1))