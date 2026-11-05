#!/usr/bin/env python
"""Custom v3: inspect the mates of the 4 tumor alt reads at chr1:12700623.
Q: does each fragment's mate cover the locus, and what base does it show?
Also: BQ profile across each alt read (quality collapse pattern)."""
import os, sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr1", 12700623, "G", "T"
POS0 = POS1 - 1
ALT_NAMES = None

def refmap(aln):
    ref2q = {}
    rp, qp = aln.reference_start, 0
    for op, l in (aln.cigartuples or []):
        if op in (0, 7, 8):
            for k in range(l):
                ref2q[rp + k] = qp + k
            rp += l; qp += l
        elif op == 1:
            qp += l
        elif op in (2, 3):
            rp += l
        elif op == 4:
            qp += l
    return ref2q

def main():
    bt = bam_access.open_tumor()
    alt_recs = {}
    for aln in bt.fetch(CHROM, POS0 - 5, POS0 + 5):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
            continue
        r2q = refmap(aln)
        if POS0 not in r2q:
            continue
        base = aln.query_sequence[r2q[POS0]].upper()
        if base != ALT:
            continue
        alt_recs[aln.query_name] = dict(
            aln=aln, base=base, bq=int(aln.query_qualities[r2q[POS0]]),
            mapq=aln.mapping_quality, rev=aln.is_reverse,
            ref_start=int(aln.reference_start),
            read1=aln.is_read1, mate_ref_start=int(aln.next_reference_start),
            mate_ref_end=None,
        )
    print(f"ALT reads found: {len(alt_recs)}")
    for name, r in alt_recs.items():
        a = r["aln"]
        print(f"\n== {name} base={r['base']} BQ={r['bq']} mapq={r['mapq']} "
              f"read1={r['read1']} rev={r['rev']} ref_start={r['ref_start']} "
              f"mate_start={r['mate_ref_start']} mate_end={r['mate_ref_end']} "
              f"insert={a.template_length} proper={a.is_proper_pair}")
        # quality + base profile across the whole read
        if a.query_qualities and a.query_sequence:
            q = a.query_qualities; s = a.query_sequence
            qs = "".join("|" if v >= 30 else ("+" if v >= 20 else ".") for v in q)
            print(f"   BQ profile (|>=30, +>=20, .<20): {qs}")
        # mate
        try:
            mate = bt.mate(a)
        except (ValueError, StopIteration) as e:
            print("   mate: unavailable (%s)" % e); mate = None
        if mate is not None:
            m2q = refmap(mate)
            seq = mate.query_sequence; qual = mate.query_qualities
            covers = POS0 in m2q
            info = (f"mate: read{1 if mate.is_read1 else 2} rev={mate.is_reverse} "
                    f"mapq={mate.mapping_quality} ref_start={mate.reference_start} "
                    f"covers_locus={covers}")
            if covers:
                mb = seq[m2q[POS0]].upper()
                mbq = int(qual[m2q[POS0]]) if qual else None
                info += f" mate_base={mb} mate_BQ={mbq} (variant calls {'SUPPORT' if mb==ALT else 'CONTRADICT' if mb==REF else 'OTHER'})"
                # mate mismatches in +/-15 window
                # ref baseline from consensus: reuse known window
                refwin = {-15:'A',-14:'T',-13:'T',-12:'T',-11:'T',-10:'T',-9:'G',-8:'T',-7:'A',
                          -6:'T',-5:'T',-4:'T',-3:'T',-2:'T',-1:'T',0:'G',1:'T',2:'A',3:'G',4:'A',
                          5:'G',6:'A',7:'C',8:'G',9:'G',10:'G',11:'G',12:'A',13:'T',14:'T',15:'T'}
                mmm = [(d, seq[m2q[POS0+d]].upper(), int(qual[m2q[POS0+d]]) if qual else None)
                       for d in range(-15, 16) if d in m2q and d in refwin
                       and seq[m2q[POS0+d]].upper() != refwin[d]]
                info += f"\n   mate mismatches in +/-15: {mmm}"
            print("  ", info)
    bt.close()

if __name__ == "__main__":
    main()