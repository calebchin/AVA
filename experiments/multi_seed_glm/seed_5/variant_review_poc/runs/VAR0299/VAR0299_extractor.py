#!/usr/bin/env python
"""Custom deep-dive for VAR0299 chr7:44185002 T>A (agent-modified copy).

Added features vs the shared extractor (changes noted in adjudication):
  * strand-aware per-read geometry: d5/d3 (variant offset from 5'/3' query ends),
    CIGAR, mate start, duplicate flag for each alt read
  * baseline distribution of distance-to-nearest-end among REF reads at the same
    locus (same sample), so alt-read end clustering is judged vs local background
  * mismatch positions along the query for alt reads, computed against a
    local pileup consensus +/-60bp (are extra mismatches bunched at read ends?)
  * flanking +-10bp window per-base counts (neighboring variant context)
Writes deep_evidence.json and prints a summary. Reads only alignment files.
"""
import json, sys, statistics as st
from collections import Counter
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr7", 44185002, "T", "A"
POS0 = POS1 - 1
DEEP = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0299/deep_evidence.json"
WIN = 60  # consensus window half-width


def ranged_pileup_counts(bam, start, end, min_bq):
    """One pileup pass over [start, end); returns {pos0: Counter} of primary high-BQ bases
    plus {pos0: dskip_count} for del/skip columns."""
    base_c = {}; dskip = {}
    for col in bam.pileup(CHROM, start, end, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=min_bq, ignore_overlaps=False):
        p = col.reference_pos
        c = base_c.setdefault(p, Counter()); dskip.setdefault(p, 0)
        for pr in col.pileups:
            aln = pr.alignment
            if pr.query_position is None:
                dskip[p] += 1; continue
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            c[aln.query_sequence[pr.query_position].upper()] += 1
    return base_c, dskip


def consensus_refseq(bam):
    """Majority-base pseudo-reference over [POS0-WIN, POS0+WIN] from high-BQ primary pileup."""
    cs, _ = ranged_pileup_counts(bam, max(0, POS0 - WIN), POS0 + WIN + 1, 15)
    return {p: c.most_common(1)[0][0] for p, c in cs.items() if c}


def mismatches_on_query(aln, refseq):
    out = []
    refpos = aln.reference_start
    qpos = 0
    if aln.cigartuples is None:
        return out
    for op, l in aln.cigartuples:
        if op == 4:
            qpos += l
        elif op == 0:
            for i in range(l):
                rb = refseq.get(refpos + i)
                qb = aln.query_sequence[qpos + i].upper()
                if rb is not None and qb != rb:
                    out.append((qpos + i, rb, qb))
            refpos += l; qpos += l
        elif op == 1:
            qpos += l
        elif op in (2, 3):
            refpos += l
        elif op == 5:
            pass
        else:
            break
    return out


def window_counts(bam, cs, dskip):
    rows = []
    for p in range(POS0 - 10, POS0 + 11):
        if p < 0:
            continue
        c = cs.get(p, Counter())
        rows.append(dict(pos=p + 1, counts=dict(sorted(c.items())),
                         depth=sum(c.values()), del_skip=dskip.get(p, 0)))
    return rows


report = {}
for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    refseq = consensus_refseq(bam)
    recs = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            rec = dict(name=aln.query_name, base=None, bq=None, mapq=int(aln.mapping_quality),
                       rev=bool(aln.is_reverse), dup=bool(aln.is_duplicate),
                       sec=bool(aln.is_secondary), supp=bool(aln.is_supplementary),
                       qcfail=bool(aln.is_qcfail), start=int(aln.reference_start),
                       ref_end=int(aln.reference_end) if aln.reference_end else None,
                       cigar=aln.cigarstring, qlen=aln.query_length,
                       mate_start=(int(aln.next_reference_start) if aln.next_reference_start >= 0 else None),
                       nm=None)
            try: rec["nm"] = int(aln.get_tag("NM"))
            except KeyError: pass
            if pr.query_position is not None and aln.query_sequence is not None:
                rec["base"] = aln.query_sequence[pr.query_position].upper()
                if aln.query_qualities is not None:
                    rec["bq"] = int(aln.query_qualities[pr.query_position])
                rec["d5"] = pr.query_position
                rec["d3"] = aln.query_length - 1 - pr.query_position
            recs.append(rec)

    prim = [r for r in recs if not (r["dup"] or r["sec"] or r["supp"] or r["qcfail"])
            and r["base"] is not None]
    ref_r = [r for r in prim if r["base"] == REF]
    alt_r = [r for r in prim if r["base"] == ALT]
    oth_r = [r for r in prim if r["base"] not in (REF, ALT)]

    ref_endd = sorted(min(r["d5"], r["d3"]) for r in ref_r)
    alt_endd = sorted(min(r["d5"], r["d3"]) for r in alt_r)
    ref_near30 = sum(1 for d in ref_endd if d <= 30)
    ref_near15 = sum(1 for d in ref_endd if d <= 15)
    ref_near12 = sum(1 for d in ref_endd if d <= 12)

    alt_detail = []
    for r in recs:
        if r["base"] != ALT:
            continue
        d = dict(start=r["start"], rev=r["rev"], mapq=r["mapq"], bq=r["bq"], nm=r["nm"],
                 d5=r["d5"], d3=r["d3"], near_end=min(r["d5"], r["d3"]),
                 cigar=r["cigar"], ref_end=r["ref_end"], dup=r["dup"],
                 mate_start=r["mate_start"], qlen=r["qlen"])
        if not r["dup"]:
            aln = [al for al in bam.fetch(CHROM, r["start"], max(r["start"] + 1, (r["ref_end"] or r["start"] + 1)))
                   if al.query_name == r["name"] and not (al.is_secondary or al.is_supplementary)
                   and int(al.reference_start) == r["start"]]
            a = aln[0] if aln else None
            if a is not None:
                mm = mismatches_on_query(a, refseq)
                qlen = a.query_length
                d["mismatch_query_positions"] = [mp for mp, _, _ in mm]
                d["mismatch_d3"] = sorted(qlen - 1 - mp for mp, _, _ in mm)
                d["n_mismatch"] = len(mm)
                d["extra_mismatch_d3"] = [qlen - 1 - mp for mp, rb, qb in mm if not (qb == ALT and rb == REF)]
        alt_detail.append(d)

    report[tag] = dict(
        depth=len(prim), n_ref=len(ref_r), n_alt=len(alt_r), n_other=len(oth_r),
        other_bases=dict(Counter(r["base"] for r in oth_r)),
        vaf=round(len(alt_r) / max(1, len(ref_r) + len(alt_r)), 4),
        alt_strand_fwd=sum(1 for r in alt_r if not r["rev"]),
        alt_strand_rev=sum(1 for r in alt_r if r["rev"]),
        alt_bq=[r["bq"] for r in alt_r], alt_mapq=[r["mapq"] for r in alt_r],
        alt_nm=[r["nm"] for r in alt_r],
        alt_d5=sorted(r["d5"] for r in alt_r), alt_d3=sorted(r["d3"] for r in alt_r),
        alt_dist_to_near_end=alt_endd,
        ref_dist_to_near_end=ref_endd,
        ref_d3=sorted(r["d3"] for r in ref_r),
        ref_frac_d3_le12=round(sum(1 for r in ref_r if r["d3"] <= 12) / max(1, len(ref_r)), 3),
        ref_frac_d3_6_12=round(sum(1 for r in ref_r if 6 <= r["d3"] <= 12) / max(1, len(ref_r)), 3),
        read_table=[dict(base=r["base"], bq=r["bq"], mapq=r["mapq"], rev=r["rev"],
                         start=r["start"], qlen=r["qlen"], d5=r.get("d5"), d3=r.get("d3"))
                    for r in sorted(prim, key=lambda x: x["start"])],
        ref_frac_within30=round(ref_near30 / max(1, len(ref_endd)), 3),
        ref_frac_within15=round(ref_near15 / max(1, len(ref_endd)), 3),
        ref_frac_within12=round(ref_near12 / max(1, len(ref_endd)), 3),
        ref_d5_quantiles=dict(p10=ref_endd[0], p25=ref_endd[len(ref_endd)//4],
                              p50=ref_endd[len(ref_endd)//2],
                              p75=ref_endd[3*len(ref_endd)//4], p90=ref_endd[9*len(ref_endd)//10]),
        alt_reads=alt_detail,
        alt_dup_reads=sum(1 for r in recs if r["base"] == ALT and r["dup"]),
        window=window_counts(bam, *ranged_pileup_counts(bam, POS0 - 10, POS0 + 11, 0)),
    )
    bam.close()

with open(DEEP, "w") as fh:
    json.dump(report, fh, indent=2)

for tag in ("tumor", "normal"):
    r = report[tag]
    print(f"== {tag} == depth={r['depth']} ref={r['n_ref']} alt={r['n_alt']} other={r['n_other']} "
          f"vaf={r['vaf']} strand f/r={r['alt_strand_fwd']}/{r['alt_strand_rev']}")
    print(f"  alt bq={r['alt_bq']} mapq={r['alt_mapq']} nm={r['alt_nm']}")
    print(f"  alt d5={r['alt_d5']} d3={r['alt_d3']} near_end={r['alt_dist_to_near_end']}")
    print(f"  ref near_end frac<=30={r['ref_frac_within30']} <=15={r['ref_frac_within15']} <=12={r['ref_frac_within12']} n={r['n_ref']}")
    print(f"  ref quantiles={r['ref_d5_quantiles']}")
    for d in r["alt_reads"]:
        print(f"  altread start={d['start']} rev={d['rev']} mapq={d['mapq']} bq={d['bq']} nm={d['nm']} "
              f"near_end={d['near_end']} (d5={d['d5']},d3={d['d3']}) cigar={d['cigar']} refend={d['ref_end']} "
              f"dup={d['dup']} mate={d['mate_start']} mismQ={d.get('mismatch_query_positions')} "
              f"extraMism_d3={d.get('extra_mismatch_d3')}")
print("TUMOR window counts:")
for row in report["tumor"]["window"]:
    print(f"  {row['pos']}: {row['counts']} dskip={row['del_skip']}")
print("NORMAL window counts:")
for row in report["normal"]["window"]:
    print(f"  {row['pos']}: {row['counts']}")