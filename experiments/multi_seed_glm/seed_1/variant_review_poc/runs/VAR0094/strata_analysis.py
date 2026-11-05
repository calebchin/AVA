#!/usr/bin/env python
"""VAR0094 stratified artifact test: error/allele pattern by (strand, read-in-pair,
qpos stratum) at the locus, plus local reference context."""
import json, os, sys
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS0, REF, ALT = "chr3", 10018522, "T", "C"

def strata(bam, label):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or a.query_sequence is None:
                continue
            qlen = a.query_length or len(a.query_sequence)
            base = a.query_sequence[qpos].upper()
            bq = int(a.query_qualities[qpos]) if a.query_qualities else None
            rows.append(dict(base=base, rev=a.is_reverse, read1=a.is_read1,
                             qpos=qpos, qlen=qlen, bq=bq, end_dist=min(qpos, qlen - 1 - qpos),
                             mapq=a.mapping_quality))
    print(f"== {label}: {len(rows)} primary reads at locus ==")
    # stratum table
    strata_tbl = {}
    for r in rows:
        key = ("rev" if r["rev"] else "fwd", "read1" if r["read1"] else "read2",
               "tail<=7" if r["end_dist"] <= 7 else "interior")
        s = strata_tbl.setdefault(key, Counter())
        s[r["base"]] += 1
        if r["base"] == ALT:
            s["alt_bqs"] = strata_tbl.setdefault(key, Counter())
    for k in sorted(strata_tbl, key=str):
        c = strata_tbl[k]
        tot = sum(v for b, v in c.items() if isinstance(b, str) and len(b) == 1)
        print(f"  {k}: n={tot} bases={dict((b,v) for b,v in c.items() if isinstance(b,str) and len(b)==1)}")
    # alt reads detail with stratum
    for r in rows:
        if r["base"] == ALT:
            print(f"  ALT read: rev={r['rev']} read1={r['read1']} qpos={r['qpos']}/{r['qlen']} end_dist={r['end_dist']} bq={r['bq']} mapq={r['mapq']}")
    # bq of tails on ref reads (are tails low-quality here?)
    tails_ref = [r["bq"] for r in rows if r["base"] == REF and r["end_dist"] <= 7]
    tail_alt = [r["bq"] for r in rows if r["base"] == ALT and r["end_dist"] <= 7]
    if tails_ref:
        tails_ref.sort()
        print(f"  ref reads in tail<=7 end_dist: n={len(tails_ref)} bq min/med/max={tails_ref[0]}/{tails_ref[len(tails_ref)//2]}/{tails_ref[-1]}")
    inter_ref = [r["bq"] for r in rows if r["base"] == REF and r["end_dist"] > 7]
    if inter_ref:
        inter_ref.sort()
        print(f"  ref reads interior:            n={len(inter_ref)} bq min/med/max={inter_ref[0]}/{inter_ref[len(inter_ref)//2]}/{inter_ref[-1]}")
    return rows

dt = bam_access.open_tumor(); strata(dt, "TUMOR"); dt.close()
dn = bam_access.open_normal(); strata(dn, "NORMAL"); dn.close()

# reference context +-15 around the locus via MD-tagged read
dt = bam_access.open_tumor()
for a in dt.fetch(CHROM, POS0 - 50, POS0 + 50):
    if not a.is_secondary and not a.is_supplementary and a.reference_start <= POS0 < a.reference_end:
        ctx = ""
        for qpos, refpos, refbase in a.get_aligned_pairs(with_seq=True):
            if refpos is not None and abs(refpos - POS0) <= 15 and refbase:
                if refpos == POS0:
                    ctx += "[" + REF.lower() + "]"
                else:
                    ctx += refbase.upper()
        print(f"TUMOR ref context({CHROM}:{POS0+1-15}..{POS0+15+1}): {ctx}")
        # read sequence context of an alt read for comparison
        break
dt.close()