import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

POS = 65909012  # 1-based
REF, ALT = "A", "T"

out = {"context_window": {}, "alt_read_details": [], "other_alt_bases": {}}

for name, fh in (("tumor", open_tumor()), ("normal", open_normal())):
    # window pileup: counts of each base across +-6bp window
    win = collections.defaultdict(collections.Counter)
    reads_here = []
    for r in fh.fetch("chr5", POS - 1, POS):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq = r.query_sequence
        if seq is None:
            continue
        reads_here.append(r)
        for i, (qpos, refpos) in enumerate(r.get_aligned_pairs(matches_only=True, with_seq=False)):
            if refpos is None:
                continue
            if POS - 7 <= refpos + 1 <= POS + 7:
                b = seq[qpos]
                win[refpos + 1][b] += 1
    out["context_window"][name] = {str(p): dict(c) for p, c in sorted(win.items())}

    if name != "tumor":
        continue
    # detailed per-read view of the 3 alt reads: all mismatches within read
    for r in reads_here:
        if r.query_sequence is None or POS - 1 < r.reference_start or POS - 1 >= r.reference_end:
            continue
        seq = r.query_sequence
        pairs = dict((rp, qp) for qp, rp in r.get_aligned_pairs(matches_only=True) if rp is not None)
        qp = pairs.get(POS - 1)
        if qp is None or seq[qp] != ALT:
            continue
        mism = []
        for qp2, rp2 in r.get_aligned_pairs(matches_only=True):
            if rp2 is None:
                continue
            b = seq[qp2]
            if b not in "ACGT":
                continue
            # read base vs implied ref: use reference from alignment? we only have read base;
            # compare against pileup consensus: skip, just record distance from variant and base
            mism.append((rp2 + 1, b))
        out["alt_read_details"].append({
            "qname": r.query_name, "start": r.reference_start + 1, "end": r.reference_end,
            "strand": "+" if not r.is_reverse else "-",
            "len": r.query_length,
            "bq_at_alt": r.query_qualities[qp] if r.query_qualities is not None else None,
            "variant_pos_from_start": POS - r.reference_start,
            "from_read_end": r.reference_end - POS,
            "mismatch_positions_rel_variant": [m[0] - POS for m in mism if m[1] not in ("A", "T", "C", "G")][:0],
        })

# ref-read error profile in tumor at this base: what other bases appear and their BQ
# also compute: per-read alt support across nearby positions for the 3 alt reads' full NM vs ref reads

print(json.dumps(out["context_window"], indent=1))
for d in out["alt_read_details"]:
    print(d)