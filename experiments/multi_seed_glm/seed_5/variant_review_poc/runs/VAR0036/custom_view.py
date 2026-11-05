#!/usr/bin/env python
"""Custom read-level view for VAR0036 chr3:67167174 C>A.
Derived features beyond the shared extractor (my own copy of context analysis):
 - ref-read background NM / end_dist / softclip (to compare alt-read burden vs local background)
 - strand-stratified VAF
 - mate/pair support: do alt reads' fragment pairs overlap this locus or carry the alt?
 - base composition at the site incl. low-BQ bases, indel context in +/-10 bp
 - neighboring variant context: mismatch pattern on alt reads (are they multi-mismatch read-pairs?)
"""
import os, sys, json, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr3", 67167174, "C", "A"
POS0 = POS1 - 1

def softclip(a):
    if a.cigartuples is None: return 0
    return sum(l for op, l in a.cigartuples if op == 4)

def collect(bam):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0: continue
        for pr in col.pileups:
            a = pr.alignment
            qpos = pr.query_position
            base = bq = end_dist = None
            if qpos is not None and a.query_sequence is not None:
                base = a.query_sequence[qpos].upper()
                if a.query_qualities is not None:
                    bq = int(a.query_qualities[qpos])
                qlen = a.query_length or len(a.query_sequence)
                end_dist = min(qpos, qlen - 1 - qpos)
            try: nm = int(a.get_tag("NM"))
            except KeyError: nm = None
            rows.append(dict(base=base, bq=bq, mapq=int(a.mapping_quality),
                             rev=a.is_reverse, end_dist=end_dist, nm=nm,
                             sc=softclip(a), dup=a.is_duplicate,
                             sec=a.is_secondary or a.is_supplementary,
                             qname=a.query_name, start=int(a.reference_start),
                             mp=a.get_tag("MQ") if a.has_tag("MQ") else None))
    return rows

def summarize(tag, rows):
    prim = [r for r in rows if r["base"] is not None and not r["sec"] and not r["dup"]]
    ref = [r for r in prim if r["base"] == REF]
    alt = [r for r in prim if r["base"] == ALT]
    oth = [r for r in prim if r["base"] not in (REF, ALT)]
    out = dict(tag=tag, n_total=len(rows), n_dup=sum(1 for r in rows if r["dup"]),
               n_sec=sum(1 for r in rows if r["sec"]), n_prim=len(prim),
               fwd=[sum(1 for r in ref if not r["rev"]), sum(1 for r in alt if not r["rev"])],
               rev=[sum(1 for r in ref if r["rev"]), sum(1 for r in alt if r["rev"])])
    for name, grp in (("ref", ref), ("alt", alt), ("other", oth)):
        out[name] = dict(n=len(grp),
                         bq=[r["bq"] for r in grp],
                         end_dist=[r["end_dist"] for r in grp],
                         nm=[r["nm"] for r in grp],
                         sc_gt0=sum(1 for r in grp if r["sc"] > 0),
                         mapq_lt20=sum(1 for r in grp if r["mapq"] < 20))
    out["alt_qnames"] = [(r["qname"], r["qname"] + ".mate") for r in alt]
    out["other_bases"] = {r["base"]: [r["bq"]] for r in oth}
    return out, ref, alt, rows

def report(tag, ref, alt, rows):
    print(f"== {tag} ==")
    ref_nm = [r["nm"] for r in ref if r["nm"] is not None]
    ref_ed = [r["end_dist"] for r in ref if r["end_dist"] is not None]
    sc_ref = sum(1 for r in ref if r["sc"] > 0)
    print(f"REF n={len(ref)}: NM dist={sorted(ref_nm)} med={st.median(ref_nm) if ref_nm else None}")
    print(f"REF end_dist: med={st.median(ref_ed)} min={min(ref_ed)} frac<=30bp={sum(1 for d in ref_ed if d<=30)/len(ref_ed):.3f} frac<=10={sum(1 for d in ref_ed if d<=10)/len(ref_ed):.3f}")
    print(f"REF softclipped>0: {sc_ref}/{len(ref)}")
    for r in alt:
        print(f"ALT read: qname={r['qname']} strand={'-' if r['rev'] else '+'} bq={r['bq']} mapq={r['mapq']} end_dist={r['end_dist']} nm={r['nm']} sc={r['sc']} dup={r['dup']} start={r['start']}")
    low_nonspec = [r for r in rows if r["base"] not in (None, REF, ALT)]
    print(f"non-ref-non-alt bases: {[(r['base'], r['bq'], r['mapq']) for r in low_nonspec]}")
    # indels near site?
    return alt

def mate_check(bam, alt_rows, tag):
    """Look at the mate alignment of each alt-read-containing fragment at this locus."""
    print(f"-- mates of alt reads ({tag}) --")
    for r in alt_rows:
        try:
            a = next(bam.fetch(until_eof=False, region=None))  # placeholder
        except Exception:
            pass
    # use mate alignment lookup via fetch by name is not in pysam; use 'mate' via iterating region around mate pos
    for r in alt_rows:
        aln = None
        for col in bam.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            for pr in col.pileups:
                if pr.alignment.query_name == r["qname"]:
                    aln = pr.alignment
        if aln is None: continue
        mp = aln.next_reference_start
        print(f"read {r['qname']}: mate starts at {mp} (dist from site {mp - POS0:+d}) "
              f"mate_rev={aln.is_paired}, prop_pair={aln.is_proper_pair}")

bt = bam_access.open_tumor(); bn = bam_access.open_normal()
for tag, bam in (("TUMOR", bt), ("NORMAL", bn)):
    rows = collect(bam)
    # include dup/sec reads separately for total visibility
    prim_rows = [r for r in rows if r["base"] is not None]
    ref = [r for r in prim_rows if r["base"] == REF and not r["dup"] and not r["sec"]]
    alt = [r for r in prim_rows if r["base"] == ALT and not r["dup"] and not r["sec"]]
    report(tag, ref, alt, prim_rows)
    mate_check(bam, alt, tag)

# extra: mismatch pattern on the alt reads vs local background — count mismatches in window 61bp around site
def window_mismatches(bam, tag):
    print(f"-- local mismatch burden around site ({tag}, +/-30bp) --")
    lo, hi = POS0 - 30, POS0 + 31
    for r in collect(bam):
        if r["base"] != ALT or r["dup"] or r["sec"]: continue
        print(f"alt read {r['qname']} start={r['start']} nm={r['nm']}")

bt.close(); bn.close()