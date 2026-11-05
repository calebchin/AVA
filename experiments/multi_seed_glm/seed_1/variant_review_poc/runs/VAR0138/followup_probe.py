#!/usr/bin/env python
"""Follow-up: inspect exact query bases/quals around the variant on tumor
alt reads vs ref reads, and the consensus per column; check +/-3 context on
every read; verify no indels and alignment integrity for alt reads."""
import sys, os
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr14", 22253328, "C", "A"
POS0 = POS1 - 1
W = 6

def bad(a):
    return a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail

for tag, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    cols = {}
    readrows = {}
    for col in bam.pileup(CHROM, POS0 - W, POS0 + W + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=True):
        p = col.reference_pos
        for pr in col.pileups:
            aln = pr.alignment
            if bad(aln):
                continue
            qpos = pr.query_position
            if qpos is not None and aln.query_sequence is not None:
                bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else -1
                cols.setdefault(p, []).append((aln.query_sequence[qpos].upper(), aln.query_name))
                readrows.setdefault(aln.query_name, {})[p] = (aln.query_sequence[qpos].upper(), bq)
    print(f"== {tag} column consensus (offset: base count) ==")
    for p in sorted(cols):
        c = Counter(b for b, _ in cols[p])
        off = p - POS0
        if off in (-4, -3, -2, -1, 0, 1, 2, 3, 4):
            print(f"  off={off:+d} pos0={p}: {dict(c.most_common(4))}")
    rows = sorted(readrows.items(), key=lambda kv: kv[1].get(POS0, ("_",))[0] != ALT)
    print(f"== {tag} per-read +/-3 context rows (offset:base_q) ==")
    n_shown = 0
    for name, obs in rows:
        at0 = obs.get(POS0, (None,))[0]
        if at0 != ALT:
            continue
        n_shown += 1
        ctx = " ".join(
            f"{off:+d}:{obs[p][0]}({obs[p][1]})" if p in obs else f"{off:+d}:."
            for off, p in ((-4, POS0-4), (-3, POS0-3), (-2, POS0-2), (-1, POS0-1),
                           (0, POS0), (+1, POS0+1), (+2, POS0+2), (+3, POS0+3)))
        print(f"  ALT {name}: {ctx}")
    # a few ref reads for contrast
    shown = 0
    for name, obs in rows:
        at0 = obs.get(POS0, (None,))[0]
        if at0 == ALT:
            continue
        shown += 1
        if shown > 15:
            break
        ctx = " ".join(
            f"{off:+d}:{obs[p][0]}({obs[p][1]})" if p in obs else f"{off:+d}:."
            for off, p in ((-4, POS0-4), (-3, POS0-3), (-2, POS0-2), (-1, POS0-1),
                           (0, POS0), (+1, POS0+1), (+2, POS0+2), (+3, POS0+3)))
        print(f"  REF {name}: {ctx}")
    # cigar detail around window for reads containing ALT at pos0
    print(f"== {tag} alt-read CIGAR/positioning detail ==")
    for aln in bam.fetch(CHROM, POS0 - W, POS0 + W + 1):
        if bad(aln) or aln.query_sequence is None:
            continue
        qpos = aln.get_reference_positions(full_length=True)
        # find query index at POS0
        try:
            qi = qpos.index(POS0)
        except ValueError:
            continue
        if aln.query_sequence[qi].upper() != ALT:
            continue
        print(f"  {aln.query_name} cigar={aln.cigarstring} ref_start={aln.reference_start} "
              f"ref_end={aln.reference_end} len={len(qpos)} posIsEnd={POS0 == aln.reference_end - 1 or POS0 == aln.reference_start}")
    bam.close()