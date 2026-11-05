import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

pos0 = 9768034 - 1  # 0-based
out_extra = {}

for name, fh in [("tumor", open_tumor()), ("normal", open_normal())]:
    mism_pos = {}
    alt_mismatch_detail = []
    for r in fh.fetch("chr20", pos0, pos0 + 1):
        if r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        for qpos, refpos in r.get_aligned_pairs(matches_only=True):
            if refpos == pos0:
                continue
            bq = qual[qpos] if qual is not None else None
            m = r.query_sequence[qpos].upper()
            if bq is not None and bq < 25:
                mism_pos[refpos + 1] = mism_pos.get(refpos + 1, 0) + 1
    out_extra[name] = {"low_bq25_mismatch_positions_nonlocus": mism_pos}

# Alt reads: list their 0-based alignment start/end to check fragment spread and
# whether the variant base overlaps any indel context in the alt reads.
alts = []
for r in open_tumor().fetch("chr20", pos0, pos0 + 1):
    if r.is_secondary or r.is_supplementary or r.is_duplicate:
        continue
    if r.get_aligned_pairs(matches_only=True) is None:
        pass
    base = None
    for qpos, refpos in r.get_aligned_pairs(matches_only=True):
        if refpos == pos0:
            base = (r.query_sequence[qpos].upper(), r.query_qualities[qpos])
            break
    if base and base[0] == "A":
        # check for indel overlapping this site
        has_indel_near = any((op[0] in (1, 2)) and abs(s - pos0) < 8 for s, op in
                             zip([p for p, o in r.get_aligned_pairs() if o is None and False], []))
        indel_near = False
        if r.cigar is not None:
            refcursor = r.reference_start
            for op, ln in r.cigar:
                if op == 0:
                    if refcursor <= pos0 < refcursor + ln:
                        pass
                    refcursor += ln
                elif op in (1, 4):
                    if op == 1 and refcursor <= pos0 < refcursor + ln:
                        indel_near = True
                elif op == 2:
                    if refcursor <= pos0 < refcursor + ln:
                        indel_near = True
                    refcursor += ln
        alts.append({"start": r.reference_start + 1, "end": r.reference_end,
                     "mate_start": (r.next_reference_start + 1) if r.next_reference_start is not None else None,
                     "is_reverse": r.is_reverse, "base": base[0], "bq": base[1],
                     "indel_near_site": indel_near})

out_extra["tumor_alt_read_detail"] = alts
print(out_extra)