import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

import collections

CHROM = "chr7"
POS = 149979189  # 1-based
REF = "G"
ALT = "C"
P0 = POS - 1  # 0-based


def pileup_stats(handle, label):
    print("=" * 80)
    print(f"[{label}] site {CHROM}:{POS} {REF}>{ALT}")
    print("=" * 80)
    reads = []
    for r in handle.fetch(CHROM, P0, POS):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        # find reference offset of POS within this read
        if r.reference_end is None or r.reference_end <= P0 or r.reference_start > P0:
            continue
        # walk cigartuples to find query index at P0
        qpos = None
        refpos = r.reference_start
        for op, l in r.cigartuples:
            if op in (0, 7, 8):  # M/=/X
                if refpos <= P0 < refpos + l:
                    qpos = (P0 - refpos) + sum(
                        1 for o2, l2 in r.cigartuples[: r.cigartuples.index((op, l))]
                        if o2 in (0, 1, 4, 7, 8)
                    ) - sum(1 for o2, l2 in r.cigartuples[: r.cigartuples.index((op, l))] if o2 in (0, 7, 8) and (P0 - refpos) >= l2)
                    # simpler: recompute below
                refpos += l
            elif op == 1:  # I
                pass
                # handled below
            elif op == 2:  # D
                if refpos <= P0 < refpos + l:
                    break
                refpos += l
            elif op == 4:  # S
                pass
            elif op in (5, 6):  # H, N
                refpos += l if op == 6 else 0
        # robust approach: use get_aligned_pairs
        qpos = None
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp == P0:
                qpos = qp
                break
        if qpos is None:
            base, bq = None, None
        else:
            base = seq[qpos]
            bq = qual[qpos] if qual is not None else None
        reads.append(dict(name=r.query_name, start=r.reference_start,
                          mapq=r.mapping_quality, strand="+" if not r.is_reverse else "-",
                          base=base, bq=bq, nm=r.get_tag("NM") if r.has_tag("NM") else None,
                          mate=r.next_reference_start, len=r.query_length,
                          end=r.reference_end,
                          pair=(r.query_name, r.is_read1)))

    alt = [x for x in reads if x["base"] == ALT]
    ref = [x for x in reads if x["base"] == REF]
    print(f"depth(primary nonskipping)={len(reads)} ref={len(ref)} alt={len(alt)}")

    # mapping quality profile of ALL reads at site
    mqs = collections.Counter()
    for x in reads:
        mqs[min(x["mapq"], 60)] += 1
    low = sum(1 for x in reads if x["mapq"] < 20)
    print(f"reads MQ<20 overall: {low}/{len(reads)}")

    # per-alt-read detail: position of alt base within read, mismatches with profile
    print("\n-- ALT READS DETAIL --")
    for x in alt:
        # fetch read again for mismatch detail
        # left dist / right dist
        d_left = P0 - x["start"]
        d_right = x["end"] - 1 - P0
        print(f"  {x['name']} start={x['start']} MQ={x['mapq']} {x['strand']} BQ={x['bq']} "
              f"NM={x['nm']} leftDist={d_left} rightDist={d_right} readlen={x['len']} mateStart={x['mate']}")

    # group alt reads by fragment start+strand to detect same-fragment stacks
    print("\n-- alt fragment starts --")
    fs = collections.Counter((x["start"], x["strand"]) for x in alt)
    for k, v in sorted(fs.items()):
        print(f"  start={k[0]} strand={k[1]} count={v}")

    # mismatches pattern: which reads carry ALT - check all reads with MQ<20 at site
    print("\n-- ref reads with low MQ at site (possible misaligned fragment family) --")
    for x in sorted(ref, key=lambda y: y["mapq"])[:10]:
        print(f"  {x['name']} start={x['start']} MQ={x['mapq']} {x['strand']} base={x['base']} BQ={x['bq']} NM={x['nm']} mateStart={x['mate']}")

    # neighborhood context: consensus base at +/- 10bp among high-MQ reads, count non-ref
    return reads


def mismatch_profile(handle, label):
    """For all reads overlapping, tabulate mismatches at each offset to find a
    systematic error source (e.g. a nearby low-complexity/repeat region)."""
    print(f"\n[{label}] mismatch-per-read histogram & neighbor pileup (pos-5 .. pos+5)")
    win = range(P0 - 5, P0 + 6)
    per_pos = {p: collections.Counter() for p in win}
    nm_hist = collections.Counter()
    for r in handle.fetch(CHROM, P0 - 300, POS + 300):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        nm_hist[r.get_tag("NM") if r.has_tag("NM") else -1] += 1
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp in per_pos and r.query_sequence is not None:
                per_pos[rp][r.query_sequence[qp]] += 1
    for p in sorted(per_pos):
        c = per_pos[p]
        tot = sum(c.values())
        top = c.most_common(3)
        extra = sum(v for k, v in c.items() if k not in ("G", "C", "T", "A"))
        mark = " <-- THIS SITE" if p == P0 else ""
        print(f"  {p+1}: tot={tot} {dict(top)} non-ACGT/others={extra}{mark}")
    print(f"[{label}] NM histogram (all reads in +/-300bp): {dict(sorted(nm_hist.items()))}")


for h, lab in ((open_tumor(), "TUMOR"), (open_normal(), "NORMAL")):
    reads = pileup_stats(h, lab)
    h.reset()
    mismatch_profile(h, lab)
    h.close()