"""Small supplementary check for VAR0229: local-context misalignment signals.

Copies nothing from the shared script; uses bam_access (read-only) per task rules.
Additional features derived:
  - per-position mismatch counts across a +/-30 bp window in TUMOR (non-variant
    mismatches on reads overlapping the locus, i.e. local error/cluster context)
  - tumor alt-read fragment start positions across the window (already in evidence)
  - indel/CIGAR-soft evidence per position (D/I/BC tags omitted; uses cigar + pairs)
"""
import sys, json, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr3", 97064756, "T", "A"
WIN = 30
p0 = POS - 1  # 0-based
vpos0 = POS - 1  # 0-based variant base


def parse_md(r):
    """Yield (ref_pos_0based, ref_base) from the MD tag, handling deletions."""
    md = r.get_tag("MD") if r.has_tag("MD") else None
    if md is None:
        return None
    pairs = []
    pos0_ref = r.reference_start
    num = ""
    i = 0
    while i < len(md):
        c = md[i]
        if c.isdigit():
            num += c
            i += 1
            continue
        if c == "^":
            i += 1
            dele = ""
            while i < len(md) and md[i].isalpha():
                dele += md[i].upper()
                i += 1
            pos0_ref += len(dele)  # deletion consumes ref
            num = ""
            continue
        if c.isalpha():
            ln = int(num) if num else 0
            pos0_ref += ln
            num = ""
            # c may be followed by another base (consecutive mismatches share a
            # match-count prefix of 0)
            pairs.append((pos0_ref, c.upper()))
            pos0_ref += 1
            i += 1
            continue
        i += 1
    return pairs


def pos_counts(sample_fh):
    mm_counts = collections.Counter()
    depth_by_pos = collections.Counter()
    base_counts_var = collections.Counter()
    reads = sample_fh.fetch(CHROM, p0 - WIN, p0 + WIN + 1)
    for r in reads:
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        if not r.cigarstring:
            continue
        seq = r.query_sequence
        if seq is None:
            continue
        md_pairs = parse_md(r)
        if md_pairs is None:
            continue
        # map query positions for match blocks via cigar
        pos0_ref = r.reference_start
        qi = 0
        qpos_for_ref = {}
        for op, ln in r.cigartuples:
            if op in (0, 7, 8):
                for k in range(ln):
                    qpos_for_ref[pos0_ref + k] = qi + k
                qi += ln
                pos0_ref += ln
            elif op in (1, 4, 5):
                qi += ln
            elif op in (2, 3):
                pos0_ref += ln
        # neighbor mismatches (excluding the variant base itself):
        for rp, refb in md_pairs:
            if -10 <= rp - vpos0 <= 10:
                if rp == vpos0:
                    continue
                qk = qpos_for_ref.get(rp)
                if qk is None:
                    continue
                if seq[qk].upper() != refb:
                    mm_counts[rp] += 1
            if rp == vpos0:
                depth_by_pos[rp] += 0  # placeholder; depth counted below
        # depth and base counts within <=10 bp of the variant
        for rp, qk in qpos_for_ref.items():
            if abs(rp - vpos0) <= 10:
                depth_by_pos[rp] += 1
                if rp == vpos0:
                    base_counts_var[seq[qk].upper()] += 1
    return mm_counts, depth_by_pos, base_counts_var


out = {}

tu = open_tumor()
no = open_normal()
nmm, ndp, nbc = pos_counts(tu)
out["tumor_neighbor_mismatch_counts_within_10bp_excl_variant"] = {
    str(k - vpos0): v for k, v in sorted(nmm.items())
}
out["tumor_depth_by_pos_variant_pm10"] = {
    str(k - vpos0): v for k, v in sorted(ndp.items())
}
out["tumor_base_counts_variant_position"] = dict(nbc)

xmm, xdp, xbc = pos_counts(no)
out["normal_neighbor_mismatch_counts_within_10bp_excl_variant"] = {
    str(k - vpos0): v for k, v in sorted(xmm.items())
}
out["normal_base_counts_variant_position"] = dict(xbc)

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0229/context_out.json", "w") as f:
    json.dump(out, f, indent=2)
print(json.dumps(out, indent=2))