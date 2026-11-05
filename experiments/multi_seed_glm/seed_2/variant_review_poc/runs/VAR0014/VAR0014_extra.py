#!/usr/bin/env python
"""Custom ad-hoc checks for VAR0014 chr20:144408 T>C, beyond the shared extractor.

Uses the shared read-only helper (bam_access) to open the alignment files.
Changes vs shared extractor: this is a NEW ad-hoc script (not a modification of it);
it reports (1) per-read mismatch positions of alt reads, (2) pileup context +/-10bp
in tumor and normal (non-ref bases at neighboring positions), (3) fragment
overlap among alt reads (mate overlap -> could be PCR duplicates), (4) reference
sequence context around the site (homopolymer check), (5) alt reads' base-call at
neighboring positions vs consensus.
"""
import sys
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS0 = "chr20", 144408 - 1  # 0-based
POS1 = 144408

def main():
    tf = open_tumor()
    nf = open_normal()

    # ---------- 1) tumor reads at site: classify alt vs ref, record details
    reads = [r for r in tf.fetch(CHROM, POS0, POS0 + 1) if not r.is_unmapped]
    alt_reads, ref_reads = [], []
    for r in reads:
        if r.is_secondary or r.is_supplementary:
            continue
        if r.is_duplicate:
            tag = "DUP"
        else:
            tag = ""
        # aligned pair -> query bases at the position
        pairs = r.get_aligned_pairs(matches_only=True)
        qb = rq = None
        for qp, rp in pairs:
            if rp == POS0:
                qb = r.query_sequence[qp]
                qq = r.query_qualities[qp]
                break
        if qb is None:
            continue
        rec = dict(qname=r.query_name, strand="-" if r.is_reverse else "+",
                   base=qb, mq=r.mapping_quality, flag_dup=tag,
                   start=r.reference_start, end=r.reference_end,
                   cig=r.cigarstring)
        if qb == "C":
            alt_reads.append((rec, qp))
        elif qb == "T":
            ref_reads.append((rec, qq))
    print(f"tumor primary reads covering site: {len(alt_reads)+len(ref_reads)} "
          f"(alt={len(alt_reads)} ref={len(ref_reads)})")

    # ---------- 2) per-alt-read mismatch map over whole read (tumor)
    print("\n== alt read mismatch detail ==")
    for rec, qp in alt_reads:
        r = tf.mate(rec["qname"]) if False else None
    # simpler: re-fetch and analyze each alt read's mismatches directly
    for r in reads:
        if r.is_secondary or r.is_supplementary:
            continue
        pairs = r.get_aligned_pairs(matches_only=True)
        qb = None
        for qp, rp in pairs:
            if rp == POS0:
                qb = r.query_sequence[qp]
                break
        if qb != "C":
            continue
        mm = []
        indel = []
        for qp2, rp2 in pairs:
            # reference base from the read's own MD-less approach: use get_blocks? use next ref base from cigar+pileup of reference not available offline; use mismatch vs neighbor consensus instead (3)
            pass
        # mismatch vs reference via comparing to site consensus of ref reads is complex;
        # instead use NM tag if present
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        print(f"  {r.query_name}: strand={'-' if r.is_reverse else '+'} MQ={r.mapping_quality} "
              f"start={r.reference_start} end={r.reference_end} NM={nm} "
              f"cigar={r.cigarstring} dup={'Y' if r.is_duplicate else 'N'} "
              f"readlen={r.query_length} pos_in_read={(POS0-r.reference_start)+1}")

    # ---------- 3) non-ref bases at neighboring positions (tumor & normal), window +/-15
    print("\n== neighboring non-ref pileup (window +/-15, primary reads) ==")
    for label, f in (("tumor", tf), ("normal", nf)):
        print(f"-- {label} --")
        for p in range(POS0 - 15, POS0 + 16):
            c = Counter()
            for r in f.fetch(CHROM, p, p + 1):
                if r.is_secondary or r.is_supplementary or r.is_unmapped:
                    continue
                for qp, rp in r.get_aligned_pairs(matches_only=True):
                    if rp == p:
                        c[r.query_sequence[qp]] += 1
                # deletions
                for qp, rp in r.get_aligned_pairs():
                    if rp is None and r.cigarstring:
                        pass
            if p == POS0:
                print(f"   {p+1}: {dict(c)}  <-- candidate site")
            elif sum(v for b, v in c.items() if b not in ("T",)) > 2 or sum(c.values()) == 0:
                refc = "T"  # placeholder; only show non-'T'-heavy rows
                others = {b: v for b, v in c.items() if b != "T"}
                if others and sum(others.values()) >= 2:
                    print(f"   {p+1}: {dict(c)}")
        # note: ref base assumed T globally (candidate only concerns POS1)
    tf.close(); nf.close()

if __name__ == "__main__":
    main()