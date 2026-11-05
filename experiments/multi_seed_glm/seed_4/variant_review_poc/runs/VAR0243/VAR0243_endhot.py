"""Is chr20:40726689 (or its immediate flanks) a read-end hotspot?
Count reads by (last aligned ref base, first aligned ref base) vs ref/alt base,
in tumor and normal. Also mismatch (NM) distribution at the locus for ALL reads.
"""
import sys, json, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS = "chr20", 40726689
REF, ALT = "C", "T"

out = {}
for nm, fh in (("tumor", open_tumor()), ("normal", open_normal())):
    last_ref_base_counter = collections.Counter()   # last aligned ref coord -> by read base
    first_ref_base_counter = collections.Counter()
    by_base = collections.defaultdict(lambda: {"n": 0, "ends": collections.Counter(),
                                               "starts": collections.Counter(),
                                               "first_bases": collections.Counter(),
                                               "last_bases": collections.Counter()})
    ends_at = collections.Counter()
    for r in fh.fetch(CHROM, POS - 1, POS):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        if seq is None:
            continue
        pos0 = POS - 1 - r.reference_start
        if pos0 < 0 or pos0 >= len(seq):
            continue
        base = seq[pos0].upper()
        d = by_base[base]
        d["n"] += 1
        ref_end = r.reference_end - 1        # last aligned ref coord (0-based end-1)
        ref_start = r.reference_start
        d["ends"][ref_end - POS] += 1        # offset vs locus
        d["starts"][ref_start - POS] += 1
        ends_at[(base, ref_end - POS)] += 1
        if pos0 >= 1:
            d["first_bases"][(seq[pos0 - 1].upper(), (r.query_qualities[pos0 - 1] if r.query_qualities is not None else -1))] += 1
        if pos0 + 1 < len(seq):
            d["last_bases"][(seq[pos0 + 1].upper(), (r.query_qualities[pos0 + 1] if r.query_qualities is not None else -1))] += 1
    rec = {}
    for base, d in by_base.items():
        rec[base] = {"n": d["n"],
                     "end_offsets_ref_coord": {str(k): v for k, v in sorted(d["ends"].items())},
                     "start_offsets_ref_coord": {str(k): v for k, v in sorted(d["starts"].items())},
                     "prev_base_and_bq": [[b, q, n] for (b, q), n in sorted(d["first_bases"].items())],
                     "next_base_and_bq": [[b, q, n] for (b, q), n in sorted(d["last_bases"].items())]}
    out[nm] = rec

print(json.dumps(out, indent=1))