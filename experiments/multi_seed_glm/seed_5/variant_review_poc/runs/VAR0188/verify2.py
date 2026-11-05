#!/usr/bin/env python
"""Round 2: neighbor-position A-noise check (clean pileup per position) and
mate-read overlap check for the 6 alt-read fragments."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access  # noqa: E402

bam = bam_access.open_tumor()
alt_names = {"K00139:315:HKKFGBBXX:7:1124:20376:13623",
             "K00139:315:HKKFGBBXX:3:1227:3070:43949",
             "K00139:315:HKKFGBBXX:7:2208:10713:4762",
             "K00139:315:HKKFGBBXX:7:2110:1304:36565",
             "K00139:315:HKKFGBBXX:1:1218:13515:12779",
             "K00139:315:HKKFGBBXX:7:1121:3273:14308"}
bam.close()


def pile_one(bam, p0):
    out = []
    for col in bam.pileup("chr19", p0, p0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != p0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if pr.query_position is None or aln.query_sequence is None:
                out.append((None, aln, None)); continue
            q = int(aln.query_qualities[pr.query_position]) if aln.query_qualities is not None else None
            out.append((aln.query_sequence[pr.query_position].upper(), aln, q))
    return out


# 1) neighbor A-noise, one clean pileup per position
bam = bam_access.open_tumor()
for p1 in [21756063, 21756064, 21756065, 21756070, 21756072, 21756073]:
    p0 = p1 - 1
    rows = pile_one(bam, p0)
    prim = [(b, a, q) for b, a, q in rows if b is not None and not (a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail)]
    from collections import Counter
    c = Counter(b for b, a, q in prim)
    a_fwd = sum(1 for b, a, q in prim if b == "A" and not a.is_reverse)
    a_rev = sum(1 for b, a, q in prim if b == "A" and a.is_reverse)
    bq_a = [q for b, a, q in prim if b == "A"]
    print(f"pos {p1}: depth={len(prim)} bases={dict(c)} A f/r={a_fwd}/{a_rev} altBQ={bq_a}")
bam.close()

# 2) do the mates of the 6 alt reads overlap the locus and what base do they carry?
bam = bam_access.open_tumor()
lo, hi = 21755480, 21756080
mates = {}
for col in bam.pileup("chr19", lo, hi, truncate=False, stepper="nofilter",
                      max_depth=100000, min_base_quality=0):
    for pr in col.pileups:
        aln = pr.alignment
        if aln.query_name in alt_names:
            mates.setdefault(aln.query_name, []).append(
                dict(start=int(aln.reference_start), pos=col.reference_pos + 1,
                     base=(aln.query_sequence[pr.query_position].upper() if pr.query_position is not None else None),
                     rev=aln.is_reverse, qlen=aln.query_length, sc=aln.cigarstring))
bam.close()
for n, hits in sorted(mates.items()):
    at = [h for h in hits if h["pos"] == 21756072]
    print(n, "reads-seen:", len(hits), "first/last:", (hits[0]["start"], hits[-1]["start"] if hits else None),
          "span~", (min(h["start"] for h in hits), max(h["start"] for h in hits)),
          "base@21756072:", at[0]["base"] if at else "no-overlap")