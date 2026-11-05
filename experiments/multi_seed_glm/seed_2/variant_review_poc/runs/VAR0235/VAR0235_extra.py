"""Custom derived features for VAR0235 chr12:11468315 C>T (extractor-copy allowance).

Changes vs shared script: none to the shared copy; this is a NEW scratch script
that reuses scripts/bam_access to compute:
  - background NM distribution on REF reads at the locus (is alt NM 1-2 just background?)
  - homopolymer / immediate sequence context around the variant from read consensus
  - alt / non-ref base counts at flanking positions (-20..+20) to check for a
    local cluster of mismatches (misalignment / neighboring variant signal)
  - alt read position distribution within reads (end distance histogram)
"""
import sys, json, statistics
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr12", 11468315, "C", "T"
FLANK = 25

tum = open_tumor()
nor = open_normal()


def pileup_stats(align):
    """Per-position base counts ±FLANK and NM of ref-supporting reads at POS."""
    start, end = POS - 1 - FLANK, POS - 1 + FLANK  # 0-based
    counts = {p: {} for p in range(start, end + 1)}
    nm_ref = []
    n_alt_pos = []  # 0-based offset of variant base within read
    for r in align.fetch(CHROM, start, end + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        seq = r.query_sequence
        qual = r.query_alignment_qualities
        if seq is None:
            continue
        for qpos, rpos in r.get_aligned_pairs(matches_only=True):
            if rpos is None or qpos is None or not (start <= rpos <= end):
                continue
            b = seq[qpos].upper()
            counts[rpos][b] = counts[rpos].get(b, 0) + 1
            if rpos == POS - 1 and b == REF:
                try:
                    nm_ref.append(int(r.get_tag("NM")))
                except KeyError:
                    pass
            if rpos == POS - 1 and b == ALT:
                n_alt_pos.append(qpos)
    # read length for context
    rlens = [r.query_length for r in align.fetch(CHROM, POS - 1, POS) if not r.is_secondary]
    return counts, nm_ref, n_alt_pos, [x for x in rlens if x]


tu_counts, tu_nm_ref, tu_alt_pos, tu_len = pileup_stats(tum)
no_counts, no_nm_ref, no_alt_pos, no_len = pileup_stats(nor)

out = {
    "chrom": CHROM, "pos_0based": POS - 1,
    "tumor": {
        "n_len_reads": len(tu_len), "read_len_median": statistics.median(tu_len) if tu_len else None,
        "ref_read_nm": {"n": len(tu_nm_ref), "mean": sum(tu_nm_ref) / len(tu_nm_ref) if tu_nm_ref else None,
                        "median": statistics.median(tu_nm_ref) if tu_nm_ref else None,
                        "min": min(tu_nm_ref) if tu_nm_ref else None, "max": max(tu_nm_ref) if tu_nm_ref else None},
        "alt_offset_within_read": tu_alt_pos,
        "window_counts": {},
    },
    "normal": {
        "n_len_reads": len(no_len), "read_len_median": statistics.median(no_len) if no_len else None,
        "ref_read_nm": {"n": len(no_nm_ref), "mean": sum(no_nm_ref) / len(no_nm_ref) if no_nm_ref else None,
                        "median": statistics.median(no_nm_ref) if no_nm_ref else None},
        "window_counts": {},
    },
}

for samp, counts in (("tumor", tu_counts), ("normal", no_counts)):
    for p, c in sorted(counts.items()):
        tot = sum(c.values())
        if tot < 10:
            continue
        entry = {"total": tot, "top": sorted(c.items(), key=lambda kv: -kv[1])[:3]}
        # flag positions with a non-ref minor allele >=2 reads
        entry["minor_nonmajor"] = {k: v for k, v in entry["top"] if v < tot * 0.5}
        out[samp]["window_counts"][p - (POS - 1)] = entry

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0235/extra_features.json", "w") as f:
    json.dump(out, f, indent=2)
print(open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0235/extra_features.json").read())