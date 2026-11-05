"""Custom read-level view for VAR0057 chr4:114651204 A>T (my own scratch script)."""
import os, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS1, REF, ALT = "chr4", 114651204, "A", "T"
POS0 = POS1 - 1
FLANK = 40


def detail(bam, label, alt_only=False):
    print("=" * 70)
    print(label)
    it = bam.fetch(CHROM, POS0 - FLANK, POS0 + FLANK)
    alt_reads, all_reads = [], []
    for a in it:
        if a.is_secondary or a.is_supplementary or a.is_duplicate:
            continue
        if a.is_unmapped:
            continue
        all_reads.append(a)
    for a in all_reads:
        # find base at locus
        seq = a.query_sequence
        pos = a.reference_start
        qidx = None
        if a.cigartuples is None:
            continue
        qpos = 0
        for op, ln in a.cigartuples:
            if op in (0, 7, 8):  # M/=
                if pos <= POS0 < pos + ln:
                    qidx = qpos + (POS0 - pos)
                pos += ln; qpos += ln
            elif op == 1:  # I
                qpos += ln
            elif op == 2 or op == 3:  # D / N
                pos += ln
            elif op == 4:  # S
                qpos += ln
        if qidx is None or a.query_qualities is None:
            continue
        base = seq[qidx].upper()
        bq = int(a.query_qualities[qidx])
        dist_to_end = min(qidx, (a.query_length or len(seq)) - 1 - qidx)
        if base == ALT:
            alt_reads.append((a, qidx, bq, dist_to_end))

    print(f"primary reads overlapping flank: {len(all_reads)}; alt-supporting: {len(alt_reads)}")

    # alt-read detail: mismatches within flank
    for a, qidx, bq, de in alt_reads:
        pairs = a.get_aligned_pairs(with_seq=True)
        mm = []
        for p, q, s in pairs:
            if p is None or q is None or s is None or q >= len(seq):
                continue
            # pysam convention: s lowercase marks a mismatch position
            s = s.upper()
            r = seq[q].upper()
            if r != s:
                mm.append((a.reference_start + p - POS0, s, r,
                           int(a.query_qualities[q]) if a.query_qualities is not None else None))
        near = [m for m in mm if abs(m[0]) <= FLANK]
        mate_same_frag = ""
        try:
            mate_same_frag = (a.next_reference_start == a.reference_start and not a.is_reverse)
        except Exception:
            pass
        print(f"  {a.query_name} rev={a.is_reverse} MQ={a.mapping_quality} BQ@site={bq} enddist={de} "
              f"start={a.reference_start} mate_start={a.next_reference_start} mate_rev=? NM={a.get_tag('NM') if a.has_tag('NM') else '?'}")
        print(f"    mismatches vs ref within +/-{FLANK}bp (offset,ref,read,bq): {near}")
        print(f"    ALL mismatches (offset,ref,read,bq): {mm}")

    # mismatch-burden baseline: distribution of NM across ALL primary non-alt reads
    nms = [a.get_tag("NM") for a in all_reads if a.has_tag("NM")]
    alt_nms = [a.get_tag("NM") for a, *_ in alt_reads if a.has_tag("NM")]
    print(f"  NM all reads: n={len(nms)} mean={sum(nms)/len(nms):.2f} altNM={alt_nms}")

    # per-pileup-column ref/alt counts at flanking neighbors (local noisy-base context)
    counts = collections.defaultdict(lambda: collections.Counter())
    for a in all_reads:
        pos = a.reference_start; qpos = 0
        for op, ln in a.cigartuples:
            if op in (0, 7, 8):
                for i in range(ln):
                    gp = pos + i
                    if POS0 - FLANK <= gp < POS0 + FLANK:
                        counts[gp][a.query_sequence[qpos + i].upper()] += 1
                pos += ln; qpos += ln
            elif op == 1:
                qpos += ln
            elif op in (2, 3):
                pos += ln
            elif op == 4:
                qpos += ln
    noisy = []
    for gp in range(POS0 - 15, POS0 + 16):
        c = counts.get(gp, {})
        tot = sum(c.values())
        if tot:
            top = c.most_common(1)[0]
            frac_other = 1 - top[1] / tot
            if frac_other > 0.05:
                noisy.append((gp + 1, dict(c)))
    print("  flanking columns with >5% non-consensus bases:", noisy)

    # strand distribution of alt AND of ref reads near locus for orientation check
    ff = collections.Counter((a.is_reverse) for a in all_reads)
    print("  overall strand fwd/rev:", ff[False], "/", ff[True])


detail(open_tumor(), "TUMOR")
detail(open_normal(), "NORMAL")

# overlap check: are two alt tumor reads mates of the same fragment?
print("=" * 70)
print("FRAGMENT OVERLAP CHECK (tumor alt reads)")
t = open_tumor()
names = {}
for a in t.fetch(CHROM, POS0 - FLANK, POS0 + FLANK):
    if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_unmapped:
        continue
    names.setdefault(a.query_name, []).append(a)
for name, pair in names.items():
    for a in pair:
        seq = a.query_sequence; pos = a.reference_start; qpos = 0
        qidx = None
        for op, ln in a.cigartuples:
            if op in (0, 7, 8):
                if a.reference_start + qpos is not None:
                    pass
                if pos <= POS0 < pos + ln:
                    qidx = qpos + (POS0 - pos)
                pos += ln; qpos += ln
            elif op == 1:
                qpos += ln
            elif op in (2, 3):
                pos += ln
            elif op == 4:
                qpos += ln
        if qidx is not None and seq[qidx].upper() == ALT:
            print(f"  {name} mate_pair_reads={len(pair)} is_rev={a.is_reverse} start={a.reference_start} mate_start={a.next_reference_start}")