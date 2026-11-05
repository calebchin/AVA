"""Third custom pass for VAR0063: characterize the boundary phenomenon.

 - Print full sequence + quals of each alt-supporting read (first/last 12 bases),
   locate its non-variant mismatches vs a read-derived local consensus.
 - Baseline: for every position in +/-60bp, count how often that position is the
   leftmost/rightmost aligned base of a read, and what base such edge-calls make.
 - Check cycle index (cycle1 vs last cycle) of the alt call in each read.
 - Check per-base BQ profile near cycle ends for this run.
"""
import os, sys, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from VAR0063_bam_access import open_tumor, open_normal

CHROM, POS1, REF, ALT = "chr11", 1873867, "A", "G"
POS0 = POS1 - 1


def base_at(read, p0):
    qpos = read.get_reference_positions()
    for i, rp in enumerate(qpos):
        if rp == p0:
            return read.query_sequence[i], read.query_qualities[i], i
    return None, None, None


for label, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    bam = opener()
    print(f"===== {label} =====")
    reads = list(bam.fetch(CHROM, POS0 - 80, POS0 + 80))
    # build crude consensus from INTERNAL, high-BQ reads
    counts = collections.defaultdict(collections.Counter)
    for r in reads:
        if r.is_secondary or r.is_supplementary:
            continue
        qpos = r.get_reference_positions()
        for i, rp in enumerate(qpos):
            if r.query_qualities[i] >= 30:
                counts[rp][r.query_sequence[i]] += 1
    consensus = {p: c.most_common(1)[0][0] for p, c in counts.items()}
    region = "".join(consensus.get(p, "?") for p in range(POS0 - 25, POS0 + 26))
    print(f"consensus POS0-25..POS0+25 (X marks variant pos): {region}  (marker at idx 25: {consensus.get(POS0)})")

    # edge-call statistics: for every read, how many positions are at its aligned edge
    edge_calls = collections.defaultdict(collections.Counter)   # p0 -> base counts at edge
    for r in reads:
        if r.is_secondary or r.is_supplementary or len(r.query_sequence) < 10:
            continue
        qpos = r.get_reference_positions(full_length=True)
        # leftmost and rightmost aligned base
        i0 = next((i for i, rp in enumerate(qpos) if rp is not None), None)
        i1 = next((i for i in range(len(qpos) - 1, -1, -1) if qpos[i] is not None), None)
        if i0 is None:
            continue
        for tag, i in (("L", i0), ("R", i1)):
            p0 = qpos[i]
            edge_calls[p0][f"{tag}:{r.query_sequence[i]}"] += 1
    print("positions that serve as read ALIGNED-EDGE for >=1 read in window (edge base counts):")
    for p0 in sorted(edge_calls):
        dist = p0 - POS0
        flag = "  <-- VARIANT" if dist == 0 else ""
        print(f"  pos1={p0+1} (var{dist:+d}): {dict(edge_calls[p0])}{flag}")

    # alt reads full anatomy
    print("\nalt reads, cycle index of alt call and local mismatches:")
    for r in reads:
        if r.is_secondary or r.is_supplementary:
            continue
        b, q, qi = base_at(r, POS0)
        if b != ALT:
            continue
        qpos = r.get_reference_positions()
        seq, quals = r.query_sequence, r.query_qualities
        mism = []
        for i, rp in enumerate(qpos):
            if rp in consensus and seq[i] != consensus.get(rp) and quals[i] >= 25:
                mism.append(f"{rp+1}{consensus[rp]}>{seq[i]}(Q{quals[i]})")
        print(f"  {r.query_name} rev={r.is_reverse} len={len(seq)}")
        print(f"    head10={seq[:10]} q={list(quals[:10])}")
        print(f"    tail10={seq[-10:]} q={list(quals[-10:])}")
        print(f"    alt at query idx {qi} -> cycle {qi+1} of {len(seq)} "
              f"({'FIRST' if qi==0 else 'LAST' if qi==len(seq)-1 else 'MID'})  BQ={q}")
        print(f"    non-variant mismatches (Q>=25, vs consensus): {mism}")