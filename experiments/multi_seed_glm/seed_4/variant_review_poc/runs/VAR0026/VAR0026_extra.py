"""Extra read-level views for VAR0026 chr3:135059392 C>A (ad hoc, working dir only)."""
import sys, collections, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import pysam
import bam_access

CHROM, POS1, REF, ALT = "chr3", 135059392, "C", "A"
POS0 = POS1 - 1

for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    base_counts = collections.Counter()
    ctx = collections.defaultdict(collections.Counter)   # offset -> base counts
    alt_readpos, alt_frag_starts, alt_mates = [], [], set()
    any_nonref_bq = []
    for r in bam.fetch(CHROM, POS0 - 1, POS0 + 2):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq = r.query_sequence
        if seq is None:
            continue
        if r.reference_start <= POS0 < r.reference_end:
            idx = POS0 - r.reference_start
            # account for indels: walk pairs
            refpos, qpos = r.reference_start, 0
            base = None
            for qp, rp in r.get_aligned_pairs():
                if rp is None:
                    qpos += 1
                    continue
                if qp is not None and rp == POS0:
                    base = seq[qp]
                    bq = r.query_qualities[qp] if r.query_qualities else None
                    break
            if base is not None:
                base_counts[base] += 1
                for off in range(-3, 4):
                    p0 = POS0 + off
                    if r.reference_start <= p0 < r.reference_end:
                        for qp, rp in r.get_aligned_pairs():
                            if qp is not None and rp == p0:
                                ctx[off][seq[qp]] += 1
                                break
                if base not in (REF, None):
                    rp_in_read = (POS0 - r.reference_start) + 1
                    alt_readpos.append(rp_in_read)
                    if r.query_qualities:
                        any_nonref_bq.append(r.query_qualities[r.get_aligned_pairs() and next(qp for qp, rp in r.get_aligned_pairs() if qp is not None and rp == POS0)])
                    alt_frag_starts.append((r.reference_start, r.next_reference_start))
                    mates = (r.query_name, r.next_reference_start)
                    alt_mates.add(mates)
    print(f"== {name} ==")
    print("base counts (primary, non-dup):", dict(base_counts))
    print("local context -3..+3:", {k: dict(v) for k, v in sorted(ctx.items())})
    if alt_readpos:
        print("alt read-pos (1-based from read start):", sorted(alt_readpos))
        print("alt distinct (start,mate-start) fragments:", len(set(alt_frag_starts)), "of", len(alt_frag_starts))
    bam.close()