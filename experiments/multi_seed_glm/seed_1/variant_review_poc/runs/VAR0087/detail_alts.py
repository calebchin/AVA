#!/usr/bin/env python
"""VAR0087 alt-read detail: CIGARs and per-position disagreements with the
pileup modal base in a +/-30bp window around the site."""
import sys, json, pysam

SHARED = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts"
sys.path.insert(0, SHARED)
import bam_access

CHROM, POS, REF, ALT = "chr3", 75808337, "G", "A"
POS0 = POS - 1
WIND = 30


def window_modal(bam):
    modal = {}
    for col in bam.pileup(CHROM, POS0 - WIND, POS0 + WIND + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000, min_base_quality=0):
        tally = {}
        for pr in col.pileups:
            qpos = pr.query_position
            if qpos is None or pr.alignment.query_sequence is None:
                continue
            b = pr.alignment.query_sequence[qpos].upper()
            tally[b] = tally.get(b, 0) + 1
        if tally:
            modal[col.reference_pos] = max(tally.items(), key=lambda kv: (kv[1], kv[0]))[0]
    return modal


def main():
    bam = bam_access.open_tumor()
    modal = window_modal(bam)
    # background mismatch profile: how many reads disagree with modal at each window pos
    back = {}
    for col in bam.pileup(CHROM, POS0 - WIND, POS0 + WIND + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000, min_base_quality=0):
        p = col.reference_pos
        m = modal.get(p)
        if m is None:
            continue
        dis = 0
        for pr in col.pileups:
            qpos = pr.query_position
            if qpos is None or pr.alignment.query_sequence is None:
                continue
            if pr.alignment.query_sequence[qpos].upper() != m:
                dis += 1
        back[p] = dis
    print("window disagreement counts (non-site):",
          json.dumps({p + 1: v for p, v in back.items() if v}))

    site_reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qpos].upper()
            site_reads.append((b, aln))
    for b, aln in site_reads:
        tag = "ALT" if b == ALT else "ref" if b == REF else "other"
        if tag == "ref":
            continue
        seq = aln.query_sequence.upper()
        mm = []
        # walk aligned pairs within window
        try:
            pairs = aln.get_aligned_pairs(with_seq=False)
        except Exception:
            pairs = []
        for qp, rp in pairs:
            if rp is None or qp is None:
                continue
            if not (POS0 - WIND <= rp <= POS0 + WIND):
                continue
            qb = seq[qp]
            mb = modal.get(rp)
            if mb is None:
                continue
            if rp == POS0:
                continue
            if qb != mb:
                mm.append((rp + 1, qb, mb))
        # also count indel ops overlapping window
        ops = []
        pos = aln.reference_start
        for op, l in (aln.cigartuples or []):
            if op == 0 or op == 7 or op == 8:
                pos += l
            elif op in (1, 2, 4):
                if POS0 - WIND <= pos <= POS0 + WIND:
                    ops.append(("I" if op == 1 else "D" if op == 2 else "S", l, pos + 1))
                if op == 2:
                    pos += l
        print(f"{tag} {aln.query_name} rev={aln.is_reverse} mapq={aln.mapping_quality} "
              f"nm={aln.get_tag('NM') if aln.has_tag('NM') else '?'} "
              f"cigar={aln.cigarstring} start={aln.reference_start + 1} "
              f"mismatches={mm} indels={ops}")
    bam.close()


if __name__ == "__main__":
    main()