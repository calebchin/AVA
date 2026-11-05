#!/usr/bin/env python
"""Fast locus-only queries for VAR0320: alt-read detail, its mate, ref NM background."""
import sys, statistics as st
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POSO, REF, ALT = "chr16", 19289713, "C", "T"

def usable(a):
    return not (a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail)

def run(opener, tag):
    bam = opener()
    rows = []
    for col in bam.pileup(CHROM, POSO, POSO + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            a = pr.alignment
            qpos = pr.query_position
            if qpos is None or a.query_sequence is None:
                continue
            nm = None
            try:
                nm = int(a.get_tag("NM"))
            except Exception:
                pass
            rows.append(dict(base=a.query_sequence[qpos].upper(),
                             bq=(int(a.query_qualities[qpos]) if a.query_qualities is not None else None),
                             mapq=int(a.mapping_quality), nm=nm,
                             strand="-" if a.is_reverse else "+", qpos=qpos,
                             qlen=len(a.query_sequence), aln=a))
    c = Counter(r["base"] for r in rows)
    nms = sorted(r["nm"] for r in rows if r["nm"] is not None)
    print(f"[{tag}] base counts={dict(c)} n={len(rows)}")
    print(f"[{tag}] locus NM background: n={len(nms)} median={st.median(nms) if nms else None} "
          f"p90={nms[int(0.9*len(nms))] if nms else None} max={nms[-1] if nms else None}")
    alts = [r for r in rows if r["base"] == ALT]
    for r in alts:
        a = r["aln"]
        print(f"[{tag}] ALT read: {a.query_name} strand={r['strand']} read1={not a.is_read2} "
              f"BQ={r['bq']} MQ={r['mapq']} NM={r['nm']} qpos={r['qpos']}/{r['qlen']} "
              f"d5={r['qpos']} d3={r['qlen']-1-r['qpos']} start={a.reference_start+1} "
              f"cigar={a.cigarstring} proper={a.is_proper_pair}"
              + (f" SA={'yes' if a.has_tag('SA') else 'no'} XA={'yes' if a.has_tag('XA') else 'no'}"))
        try:
            mate = bam.mate(a)
        except Exception as e:
            mate = None
            print(f"[{tag}] ALT mate: lookup failed ({type(e).__name__})")
        if mate is not None:
            mb = None
            if mate.reference_start <= POSO < (mate.reference_end or 0) and mate.query_sequence:
                for q, p in mate.get_aligned_pairs(matches_only=True):
                    if p == POSO:
                        mb = mate.query_sequence[q].upper()
                        break
            try:
                mnm = int(mate.get_tag("NM"))
            except Exception:
                mnm = None
            print(f"[{tag}] ALT mate: covers_locus={mb is not None} base_at_locus={mb} "
                  f"MQ={mate.mapping_quality} NM={mnm} strand={'-' if mate.is_reverse else '+'} "
                  f"start={mate.reference_start+1} dup={mate.is_duplicate} "
                  f"sec={mate.is_secondary} supp={mate.is_supplementary} primary_usable={usable(mate)}")
    bam.close()

def main():
    bt = bam_access.open_tumor()
    print("== TUMOR ==")
    run(lambda: bt, "T")
    bt.close()

if __name__ == "__main__":
    main()