import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS1 = "chr14", 23248351
POS0 = POS1 - 1  # 0-based

# Reference context from first read spanning the locus
def ref_read(handle):
    for r in handle.fetch(CHROM, POS0, POS0 + 1):
        seq = r.query_sequence
        if seq and r.reference_start <= POS0 < r.reference_end:
            off = POS0 - r.reference_start
            return r.reference_start, seq
    return None, None

results = {}
for name, h in (("tumor", open_tumor()), ("normal", open_normal())):
    fwd_bases, rev_bases, pos_seen = [], [], set()
    extra_mismatch_reads = 0
    for r in h.fetch(CHROM, POS0, POS0 + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        if r.reference_start > POS0 or POS0 >= r.reference_end:
            continue
        off = POS0 - r.reference_start
        if r.query_sequence is None or off >= len(r.query_sequence):
            continue
        b = r.query_sequence[off]
        (fwd_bases if not r.is_reverse else rev_bases).append(b)
        pos_seen.add(r.reference_start)
    results[name] = dict(n_fwd=len(fwd_bases), n_rev=len(rev_bases),
                         fwd="".join(fwd_bases), rev="".join(rev_bases),
                         distinct_starts=len(pos_seen))
    h.close()

for name, res in results.items():
    print(name, res)

# Also: check read-level mismatch pattern of tumor alt reads vs ref reads at neighbors +/- 10bp
t = open_tumor()
alt_info = []
for r in t.fetch(CHROM, POS0, POS0 + 1):
    if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
        continue
    if r.reference_start > POS0 or POS0 >= r.reference_end:
        continue
    nm = r.get_tag("NM") if r.has_tag("NM") else None
    # read support of alt
    off = POS0 - r.reference_start
    q = r.query_sequence[off]
    if q == "T":
        # mismatches relative to reference across read (from cigar M blocks)
        mism = []
        for (s, qpos, rpos) in r.get_aligned_pairs(matches_only=True):
            rb, qb = None, None
            rb = r.query_sequence[qpos]
            try:
                ref_base = t.get_reference_sequence() if hasattr(t, "get_reference_sequence") else None
            except Exception:
                ref_base = None
            mism.append(rb)
        alt_info.append(dict(name=r.query_name, strand="-" if r.is_reverse else "+",
                             start=r.reference_start + 1, end=r.reference_end,
                             mq=r.mapping_quality, nm=nm, length=r.infer_query_length()))
t.close()
print("ALT reads detail:")
for a in alt_info:
    print(a)