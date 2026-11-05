#!/usr/bin/env python
"""VAR0154 probe v6: read-level cross-tab of base calls at the candidate and at
the neighboring offsets (-2, +2, +3, +4)."""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr7", 53260314, "C", "T"
POS0 = POS1 - 1
WATCH = [0, -2, 2, 3, 4]
REFMAP = {}  # offset -> ref letter (learn from majority)

for tag, opener in dict(TUMOR=bam_access.open_tumor, NORMAL=bam_access.open_normal).items():
    bam = opener()
    reads = [r for r in bam.fetch(CHROM, POS0 - 120, POS0 + 120)
             if not (r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail)]
    # learn reference letters at watched offsets via with_seq on one read
    refl = {}
    for r in reads:
        for qpos, rpos, s in r.get_aligned_pairs(with_seq=True):
            if rpos is not None and (rpos - POS0) in WATCH and isinstance(s, str):
                refl[rpos - POS0] = s.upper() if not r.is_reverse else s.upper().translate(str.maketrans("ACGT", "TGCA"))
        if len(refl) == len(WATCH):
            break
    print(f"===== {tag} ref letters: {refl}")
    ct = collections.Counter()
    rows = []
    for r in reads:
        calls2 = {}
        cq = None
        for qpos, rpos, s in r.get_aligned_pairs(with_seq=True):
            if rpos is not None and (rpos - POS0) in WATCH and qpos is not None:
                calls2[rpos - POS0] = r.query_sequence[qpos].upper()
                if rpos == POS0:
                    cq = qpos
        if 0 not in calls2:
            continue
        key = tuple(calls2.get(o, "?") for o in WATCH)  # order: 0, -2, 2, 3, 4
        ct[key] += 1
        nonref = any(calls2.get(o, ".") != refl.get(o, None) for o in WATCH)
        if nonref:
            rows.append(dict(qname=r.query_name, qlen=r.query_length,
                             bq0=(int(r.query_qualities[cq]) if cq is not None else None),
                             pattern=key, cigar=r.cigarstring,
                             nm=(int(r.get_tag("NM")) if r.has_tag("NM") else -1),
                             rev=r.is_reverse, mate_start=r.next_reference_start - 1,
                             start=r.reference_start - 1))
    print("pattern (cand, -2, +2, +3, +4) -> count:")
    for k, v in sorted(ct.items(), key=lambda x: -x[1]):
        print("  ", k, v)
    print(f"reads with any nonref call among these 5 positions: {len(rows)}")
    for row in rows:
        print("  ", row)
    bam.close()