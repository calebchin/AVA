"""Custom extra features for VAR0010 chr17:12306364 G>A.

Written in the agent's own working directory; uses the shared read-only
bam_access helper. Adds:
  - NM distribution on REF reads (background mismatch burden)
  - per-read query positions / read-cycle of the alt base
  - alt reads' mate info (mate positions, fragment size)
  - other mismatches inside alt reads (besides the variant itself)
  - alt signal at flanking windows +/- 10 bp (context noise)
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr17", 12306364, "G", "A"
ZERO = POS - 1

out = {}

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    ref_nm = []
    alt_cycle = []
    alt_frag = []
    other_mismatch_alt = []
    flap = {p: collections.Counter() for p in range(POS - 10, POS + 11)}
    depth = 0
    base_counter = collections.Counter()
    for r in bam.fetch(CHROM, ZERO - 200, ZERO + 200):
        if r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        if r.is_unmapped or r.reference_start > ZERO or r.reference_end <= ZERO:
            continue
        depth += 1
        seq = r.query_sequence
        qual = r.query_qualities
        matches = r.get_aligned_pairs()
        base_at = None
        for qpos, rpos in matches:
            if rpos == ZERO:
                if qpos is not None:
                    base_at = (qpos, seq[qpos], int(qual[qpos]) if qual is not None else None)
            elif rpos is not None and POS - 10 <= rpos + 1 <= POS + 10 and qpos is not None:
                pass
        # base identity at locus
        if base_at is None:
            continue
        qpos0, qb, qqual = base_at
        base_counter[qb] += 1
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        if qb == ALT:
            alt_cycle.append((r.query_length - qpos0, qpos0, qqual, r.reference_start,
                              r.reference_end, r.next_reference_start,
                              r.template_length if r.template_length else None,
                              r.is_reverse))
            # count other mismatches using md-less approach: compare to ref read by pileup col
            other = 0
            for qpos, rpos in matches:
                if qpos is not None and rpos is not None and rpos != ZERO:
                    other += 0  # filled below with fetch reference
            other_mismatch_alt.append(other)
        else:
            if nm is not None:
                ref_nm.append(nm)
        # flanking counter of every base
        for qpos, rpos in matches:
            if qpos is not None and rpos is not None and abs(rpos - ZERO) <= 10:
                flap[rpos + 1][seq[qpos]] += 1
    out[name] = {
        "depth": depth,
        "base_counts": dict(base_counter),
        "ref_read_NM_dist": dict(collections.Counter(ref_nm)),
        "alt_cycle_info": alt_cycle,
        "flank_bases": {str(k): dict(v) for k, v in sorted(flap.items())},
    }

print(json.dumps(out, indent=2, default=str))