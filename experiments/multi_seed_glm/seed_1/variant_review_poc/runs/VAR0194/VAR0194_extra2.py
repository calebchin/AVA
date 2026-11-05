#!/usr/bin/env python
"""Deeper views 2: mate-pair resolution, substitution-type profile of window
mismatches, strand-of-fragment analysis. Uses only alignment files."""
import sys, os, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr6", 152157933, "G", "T"
POS0 = POS1 - 1
HALF = 60
LO, HI = POS0 - HALF, POS0 + HALF + 1

def aln_view(aln):
    return dict(name=aln.query_name, flag=aln.flag, is_r1=aln.is_read1, is_r2=aln.is_read2,
                rev=aln.is_reverse, mate_rev=aln.mate_is_reverse,
                mate_chr=aln.next_reference_id, mate_pos=aln.next_reference_start,
                start=int(aln.reference_start), end=int(aln.reference_end),
                mapq=aln.mapping_quality, cigar=aln.cigarstring, dup=aln.is_duplicate)

def base_at(aln, target):
    """query base + bq at reference position target, else None"""
    if aln.query_sequence is None or not aln.cigartuples:
        return None
    qp, rp = 0, aln.reference_start
    for op, ln in aln.cigartuples:
        if op in (0, 7, 8):
            if rp <= target < rp + ln:
                b = aln.query_sequence[qp + (target - rp)].upper()
                bq = aln.query_qualities[qp + (target - rp)] if aln.query_qualities else None
                return dict(base=b, bq=int(bq) if bq is not None else None)
            qp += ln; rp += ln
        elif op in (2, 3):
            rp += ln
        elif op in (1, 4):
            qp += ln
        elif op == 6:
            qp += ln; rp += ln
    return None

for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    print(f"===== {label} =====")
    # consensus of window
    cons = {}
    for col in bam.pileup(CHROM, LO, HI, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        c = collections.Counter()
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            q = pr.query_position
            if q is not None and aln.query_sequence is not None:
                c[aln.query_sequence[q].upper()] += 1
        if c:
            cons[col.reference_pos] = c.most_common(1)[0][0]
    win = "".join(cons.get(p, "*") for p in range(LO, HI))

    # per-read mismatch profile over ALL reads overlapping the window (fetch)
    sub_types = collections.Counter()          # readbase-vs-consensus pairs
    per_read = []                              # reads with >=1 mismatch
    seen = set()
    for aln in bam.fetch(CHROM, LO, HI):
        if aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
            continue
        if aln.query_name in seen:
            continue
        seen.add(aln.query_name)
        qp, rp = 0, aln.reference_start
        mm = []
        if aln.cigartuples:
            for op, ln in aln.cigartuples:
                if op in (0, 7, 8):
                    for i in range(ln):
                        rr = rp + i
                        if LO <= rr < HI:
                            qb = aln.query_sequence[qp + i].upper()
                            cb = win[rr - LO]
                            if cb != "*" and qb != cb:
                                mm.append((rr - POS0, qb, cb,
                                           int(aln.query_qualities[qp + i]) if aln.query_qualities else None))
                    qp += ln; rp += ln
                elif op in (2, 3):
                    rp += ln
                elif op in (1, 4):
                    qp += ln
                elif op in (5,):
                    pass
                elif op == 6:
                    qp += ln; rp += ln
        base_at_site = base_at(aln, POS0)
        per_read.append(dict(view=aln_view(aln), nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
                             site=base_at_site, mism=[mm]))
    n_prim = sum(1 for r in per_read)
    with_mm = [r for r in per_read if r["mism"][0]]
    print(f"reads overlapping window (primary, by name): {n_prim}; with >=1 mismatch: {len(with_mm)}")
    for r in with_mm:
        v = r["view"]
        print(f"  {v['name']} r1={v['is_r1']} r2={v['is_r2']} rev={v['rev']} mapq={v['mapq']} "
              f"dup={v['dup']} NM={r['nm']} site={r['site']}")
        for o, qb, cb, bq in r["mism"][0]:
            print(f"      off={o:+d} read_base={qb} winref={cb} bq={bq}")
        st_txt = " ".join(f"{qb}>{cb}@{o:+d}" for o, qb, cb, _ in r["mism"][0])
        sub_types[st_txt if r["mism"][0] else "-"] += 0
        for o, qb, cb, bq in r["mism"][0]:
            sub_types[f"{qb}>{cb}"] += 1
    print("substitution-type counts over window:", dict(sub_types))
    # count how many distinct reads show a T-vs-G/C mismatch anywhere in window
    tg_reads = [r["view"]["name"] for r in per_read for o,qb,cb,bq in r["mism"][0] if qb == "T" and cb in ("G", "C")]
    print("distinct reads with T-vs-G/C mismatches in window:", sorted(set(tg_reads)))
    # alt-name deep dive
    alt_names = {r["view"]["name"] for r in per_read if r["site"] and r["site"]["base"] == ALT}
    print("names with ALT at site:", alt_names)
    for nm in alt_names:
        for aln in bam.fetch(CHROM, LO, HI):
            if aln.query_name == nm:
                b = base_at(aln, POS0)
                print("   ", aln_view(aln), "site:", b)
                print("    mate info: mate_chr_idx", aln.next_reference_id, "mate_pos", aln.next_reference_start,
                      "mate_reverse", aln.mate_is_reverse)
    bam.close()