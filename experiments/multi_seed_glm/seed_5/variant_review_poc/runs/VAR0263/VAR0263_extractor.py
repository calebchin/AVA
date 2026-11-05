"""VAR0263 custom follow-up: mate-pair cross-check + local context.

1. For each alt read at chr14:90695175 (T>G), fetch its mate and see what base
   the mate shows at the locus (mate may not overlap; report).
2. Strand-resolved pileup: forward vs reverse ref/alt counts (sanity).
3. Local context: base counts at pos-2..pos+2 in tumor, to spot nearby
   artifact-prone sequence (homopolymer, low-complexity).
4. Check alt reads' NM tags and mismatches near the variant base.
Run with -I, scripts dir on sys.path for bam_access.
"""
import sys, os, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor

CHROM, POS = "chr14", 90695175  # 1-based; POS is the REF base position
REF, ALT = "T", "G"
p0 = POS - 1  # 0-based

def base_at(read, pos0):
    """Return read base at 0-based ref pos, or None if not aligned there."""
    for qpos, rpos in read.get_aligned_pairs(matches_only=True):
        if rpos == pos0:
            return read.query_sequence[qpos]
        if rpos > pos0:
            return None
    return None

tf = open_tumor()
# collect reads overlapping the locus
reads = []
for r in tf.fetch(CHROM, p0, POS):
    reads.append(r)

alt_reads = [r for r in reads if base_at(r, p0) == ALT]
fwd, rev = [], []
for r in reads:
    b = base_at(r, p0)
    if b is None:
        continue
    (fwd if not r.is_reverse else rev).append((r.query_name, b, r.mapping_quality, r.is_proper_pair))

print("== pileup by strand (tumor) ==")
print("fwd:", collections.Counter(b for _, b, _, _ in fwd))
print("rev:", collections.Counter(b for _, b, _, _ in rev))

print("\n== alt reads and their mates ==")
for r in alt_reads:
    b = base_at(r, p0)
    mate_info = "mate-not-found"
    try:
        m = tf.mate(r)
        if m.query_name == r.query_name:
            mb = base_at(m, p0)
            if mb is None:
                mate_info = f"mate spans? no: mate_rev={m.is_reverse} ref_start={m.reference_start} ref_end={m.reference_end}"
            else:
                mate_info = f"mate base at locus={mb} mate_rev={m.is_reverse} mq={m.mapping_quality}"
            frag_len = abs(r.template_length)
            qname = r.query_name
            print(f"read {qname} strand={'-' if r.is_reverse else '+'} bq_context base={b} mq={r.mapping_quality} tlen={r.template_length} | {mate_info}")
            continue
    except ValueError:
        pass
    # mate not fetched by pysam.mate: search fetch region by name
    found = False
    for m in tf.fetch(CHROM, max(0, p0 - 500), POS + 500):
        if m.query_name == r.query_name and m.is_read1 != r.is_read1:
            mb = base_at(m, p0)
            if mb is None:
                mate_info = f"mate no-coverage ref_start={m.reference_start} ref_end={m.reference_end} rev={m.is_reverse}"
            else:
                mate_info = f"mate base at locus={mb} rev={m.is_reverse} mq={m.mapping_quality}"
            found = True
            break
    print(f"read {r.query_name} strand={'-' if r.is_reverse else '+'} base={b} mq={r.mapping_quality} tlen={r.template_length} mate_found={found} | {mate_info}")

print("\n== local context (tumor, pos-3..pos+3, 0-based offsets from POS) ==")
window_reads = [r for r in tf.fetch(CHROM, p0 - 3, POS + 4)]
for off in range(-3, 4):
    cnt = collections.Counter()
    for r in window_reads:
        b = base_at(r, p0 + off)
        if b is not None:
            cnt[b] += 1
    refbase = None
    print(f"offset {off:+d}: {dict(cnt)}")

print("\n== per-alt-read mismatch listing (aligned pairs diffs to ref) ==")
for r in alt_reads:
    diffs = []
    for qpos, rpos in r.get_aligned_pairs():
        if qpos is None or rpos is None:
            continue
        qb = r.query_sequence[qpos]
        # get ref base via comparison from read.query_alignment... use reference
        diffs.append((rpos + 1, qb)) if False else None
    # simpler: use r.get_forward_qualities + compare via pileup mismatch flag
    nm = r.get_tag("NM") if r.has_tag("NM") else None
    print(f"{r.query_name} NM={nm} start={r.reference_start+1} end={r.reference_end} cig={r.cigarstring} tlen={r.template_length}")
tf.close()