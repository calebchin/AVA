#!/usr/bin/env python
"""VAR0154 probe v5: read-level cross-tab of base calls at the candidate and at
the neighboring 'T-clustering' offsets (-2, +2, +3, +4), plus raw read context."""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr7", 53260314, "C", "T"
POS0 = POS1 - 1
WATCH = [-2, 2, 3, 4]

for tag, opener in dict(TUMOR=bam_access.open_tumor, NORMAL=bam_access.open_normal).items():
    bam = opener()
    reads = [r for r in bam.fetch(CHROM, POS0 - 120, POS0 + 120)
             if not (r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail)]
    print(f"===== {tag} =====")
    ct = collections.Counter()
    rows = []
    for r in reads:
        calls = {}
        for qpos, rpos, s in r.get_aligned_pairs():
            if rpos is None or rpos not in [POS0] or qpos is None:
                if rpos == POS0 or rpos in [POS0 + o for o in WATCH]:
                    calls[rpos - POS0] = calls.get(rpos - POS0, (None,))
                    calls[rpos - POS0] = (r.query_sequence[qpos].upper() if qpos is not None else None, qpos)
        # simpler: direct second pass
        calls2 = {}
        for qpos, rpos, s in r.get_aligned_pairs():
            if rpos is not None and (rpos == POS0 or (rpos - POS0) in WATCH) and qpos is not None:
                calls2[rpos - POS0] = r.query_sequence[qpos].upper() if qpos is not None else None
        if 0 not in calls2:
            continue
        key = (calls2[0], calls2.get(-2, "?"), calls2.get(2, "?"), calls2.get(3, "?"), calls2.get(4, "?"))
        ct[key] += 1
        if calls2[0] == ALT or (set(calls2.values()) - {REF}) != set():
            rows.append((r.query_name, r.query_length, r.query_qualities[calls2.get(0, 0)] if calls2.get(0) is not None and False else None,
                         key, r.cigarstring, int(r.get_tag("NM")) if r.has_tag("NM") else -1, r.next_reference_start - 1))
    print("pattern (cand, -2, +2, +3, +4) -> count:")
    for k, v in sorted(ct.items(), key=lambda x: -x[1]):
        print("  ", k, v)
    print("reads with any nonref call among these 5 positions:")
    for row in rows:
        print("  ", row)
    bam.close()