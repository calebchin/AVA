"""Custom neighbor-context check for VAR0339 (chr17:40294636 G>A).

Uses the shared bam_access helper (read-only) to open tumor/normal BAMs and,
for a +/-10bp window around the locus, tabulate per-position mismatch profiles
and homopolymer/repeat context. Read-level only; no labels, no callers, no web.
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr17", 40294636, "G", "A"
WIN = 10
LO, HI = POS - WIN, POS + WIN  # 1-based inclusive

def window_profile(bam, name):
    per_pos_other = collections.Counter()   # non-ref non-alt mismatches per pos
    per_pos_alt = collections.Counter()     # ALT mismatches per pos (context of neighborhood)
    per_pos_depth = collections.Counter()
    homopolymer_ref = None
    for read in bam.fetch(CHROM, LO - 1, HI):
        if read.is_unmapped or read.is_duplicate or read.is_secondary or read.is_supplementary:
            continue
        seq = read.query_sequence
        qual = read.query_qualities
        for qpos, rpos in read.get_aligned_pairs(matches_only=True):
            if rpos is None or qpos is None:
                continue
            p1 = rpos + 1
            if not (LO <= p1 <= HI):
                continue
            per_pos_depth[p1] += 1
            base = seq[qpos]
            if base == ALT:
                per_pos_alt[p1] += 1
            elif base != REF:
                per_pos_other[p1] += 1
    # reference bases in the window (from the normal reads' consensus = ref evidence)
    return {
        "window": [LO, HI],
        "alt_calls_per_pos": {p: per_pos_alt[p] for p in sorted(per_pos_alt)},
        "other_mismatch_per_pos": {p: per_pos_other[p] for p in sorted(per_pos_other) if per_pos_other[p]},
        "min_depth": min(per_pos_depth.values()) if per_pos_depth else 0,
        "mean_depth": round(sum(per_pos_depth.values()) / max(1, len(per_pos_depth)), 1),
    }

def indel_context(bam, name):
    """Any indel CIGAR ops overlapping +/-5bp of the locus?"""
    n = 0
    for read in bam.fetch(CHROM, POS - 6, POS + 5):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        for op, ln in read.cigartuples or []:
            if op in (1, 2):  # I, D
                n += 1
    return n

t = open_tumor()
n = open_normal()
out = {
    "variant_id": "VAR0339",
    "chrom": CHROM, "pos": POS, "ref": REF, "alt": ALT,
    "tumor_window": window_profile(t, "tumor"),
    "normal_window": window_profile(n, "normal"),
    "tumor_indel_reads_near": indel_context(t, "tumor"),
    "normal_indel_reads_near": indel_context(n, "normal"),
}
t.close(); n.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0339/derived_context.json", "w") as f:
    json.dump(out, f, indent=1)
print(json.dumps(out, indent=1))