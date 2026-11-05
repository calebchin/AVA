#!/usr/bin/env python
"""Extra read-level views for VAR0252 chr5:67282064 C>T (derived from the shared
extractor copy; uses bam_access only). Computes: ref-read NM comparison, read lengths,
local mismatch context in +/-10bp, mate-level corroboration of alt fragments, and
per-alt-read mismatch position detail."""
import json, os, sys, statistics as st
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr5", 67282064, "C", "T"
POS0 = POS1 - 1
FLANK = 10


def nm_of(a):
    try:
        return int(a.get_tag("NM"))
    except KeyError:
        return None


def mism_positions(a):
    """Read-base positions (query coords) where read disagrees with ref."""
    out = []
    if a.cigartuples is None or a.query_sequence is None:
        return out
    rp, qp = a.reference_start, 0
    for op, ln in a.cigartuples:
        if op in (0, 7, 8):
            seq = a.query_sequence[qp:qp + ln]
            refseq = a.get_reference_sequence().upper() if hasattr(a, "get_reference_sequence") else None
            qp += ln
            rp += ln
        elif op == 1:
            qp += ln
        elif op in (2, 3):
            rp += ln
        elif op == 4:
            qp += ln
    return out


def local_pileup(bam):
    """For primary reads covering POS0, list mismatch positions (query coords) near the site."""
    rows = []
    for a in bam.fetch(CHROM, POS0 - FLANK, POS0 + FLANK + 1):
        if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
            continue
        if a.query_sequence is None:
            continue
        # aligned blocks: map query pos for POS0
        if not (a.reference_start <= POS0 < a.reference_end):
            continue
        pairs = a.get_aligned_pairs(with_seq=True)
        qpos0 = None
        for q, r, base in pairs:
            if r == POS0:
                qpos0 = q
                refb = base
                break
        if qpos0 is None:
            continue
        base_here = a.query_sequence[qpos0].upper()
        nm = nm_of(a)
        # mismatch positions in query coords within window around qpos0
        mp = []
        for q, r, refbase in pairs:
            if r is None or q is None:
                continue
            if abs(r - POS0) > FLANK:
                continue
            rb = refbase.upper() if refbase else None
            qb = a.query_sequence[q].upper()
            bq = int(a.query_qualities[q]) if a.query_qualities is not None else None
            if rb is None or qb != rb:
                mp.append(dict(rpos=r, qpos=q, ref=rb, read=qb, bq=bq))
        insert_ok = a.is_proper_pair
        # find mate's start via mate flags
        rows.append(dict(name=a.query_name, rev=bool(a.is_reverse), read1=bool(a.is_read1),
                         start=int(a.reference_start), end=int(a.reference_end) - 1,
                         qlen=len(a.query_sequence), base=base_here,
                         bq=int(a.query_qualities[qpos0]) if a.query_qualities is not None else None,
                         mq=int(a.mapping_quality), nm=nm, mate_start=int(a.next_reference_start),
                         proper=insert_ok, mism_near=mp))
    return rows


def summarize(tag, rows):
    base_count = {}
    for r in rows:
        base_count[r["base"]] = base_count.get(r["base"], 0) + 1
    nms = [r["nm"] for r in rows if r["nm"] is not None]
    n_all = len(rows)
    n_nm = [r["nm"] for r in rows if r["nm"] is not None and r["base"] == REF]
    n_nm_alt = [r["nm"] for r in rows if r["nm"] is not None and r["base"] == ALT]
    print(f"== {tag} window pileup: n={n_all} bases={base_count}")
    print(f"   ref-read NM: {n_nm}")
    if n_nm_alt:
        print(f"   alt-read NM: {n_nm_alt}")
    for r in rows:
        if r["base"] == ALT:
            print(f"   ALT read {r['name']} rev={r['rev']} read1={r['read1']} start={r['start']} "
                  f"end={r['end']} qlen={r['qlen']} bq={r['bq']} mq={r['mq']} nm={r['nm']} "
                  f"mate_start={r['mate_start']} proper={r['proper']} mism={r['mism_near']}")


def main():
    out = {}
    bt = bam_access.open_tumor()
    trows = local_pileup(bt)
    bt.close()
    bn = bam_access.open_normal()
    nrows = local_pileup(bn)
    bn.close()
    summarize("TUMOR", trows)
    summarize("NORMAL", nrows)
    # mate corroboration: for each alt fragment, does the mate also cover POS0?
    alts = [r for r in trows if r["base"] == ALT]
    print("\n-- mate overlap check (do alt fragments' mates cover the locus?) --")
    for r in alts:
        mate = [x for x in trows if x["name"] == r["name"] and x is not r]
        cov = [m for m in mate if m["start"] <= POS0 <= m["end"]]
        if cov:
            m = cov[0]
            print(f"   {r['name']}: mate covers locus, mate base={m['base']} bq={m['bq']} "
                  f"rev={m['rev']} read1={m['read1']} mq={m['mq']}")
        else:
            print(f"   {r['name']}: mate does NOT cover locus (mate_start={r['mate_start']})")
    json.dump(dict(tumor=trows, normal=nrows), open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0252/extra_rows.json", "w"), indent=1)


if __name__ == "__main__":
    main()