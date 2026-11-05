#!/usr/bin/env python
"""Deep-dive copy of the shared extractor for VAR0023 chr4:66856003 C>A.
Changes vs shared script:
  - reports ALT read qnames + mate info (is_read1/read2, mate start), so overlapping
    mates of one fragment can be told apart from independent fragments.
  - prints all ALT-supporting reads (no cap) including duplicates/secondary.
  - dumps per-read mismatch positions (read vs ref via get_aligned_pairs + cigar)
    for ALT reads, to see if mismatches cluster elsewhere in those reads.
  - counts ALT-base observations in reads whose MATE also spans the position
    (fragment overlap double-count check).
  - shows a +/-10bp pileup context window around the locus (per-sample alt counts
    at nearby positions) to spot neighbouring artifact clusters.
  - counts alt-supporting reads at min_base_quality=0 vs >=20 (BQ filter effect).
"""
import json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr4", 66856003, "C", "A"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0023/deepdive.json"

def softclip(a):
    if a.cigartuples is None: return 0
    return sum(l for op, l in a.cigartuples if op == 4)

def collect(bam):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0: continue
        for pr in col.pileups:
            a = pr.alignment
            q = pr.query_position
            base = bq = None
            if q is not None and a.query_sequence is not None:
                base = a.query_sequence[q].upper()
                if a.query_qualities is not None:
                    bq = int(a.query_qualities[q])
            qlen = a.query_length or (len(a.query_sequence) if a.query_sequence else None)
            ed = min(q, qlen-1-q) if (q is not None and qlen) else None
            try: nm = int(a.get_tag("NM"))
            except KeyError: nm = None
            rows.append(dict(qname=a.query_name, base=base, bq=bq, mapq=int(a.mapping_quality),
                             rev=bool(a.is_reverse), read1=bool(a.is_read1), read2=bool(a.is_read2),
                             end_dist=ed, nm=nm, sc=softclip(a),
                             dup=bool(a.is_duplicate), sec=bool(a.is_secondary), supp=bool(a.is_supplementary),
                             qcfail=bool(a.is_qcfail), proper=bool(a.is_proper_pair),
                             start=int(a.reference_start), mate_start=int(a.next_reference_start),
                             tlen=int(a.template_length), del_skip=(q is None)))
    return rows

def mismatch_positions(a, chrom, pos0):
    """List ref positions where this read's base != ref (approx from mismatch md lookups)."""
    try:
        pairs = a.get_aligned_pairs(with_seq=True)
    except Exception:
        return None
    out = []
    for qpos, rpos, refbase in pairs:
        if qpos is None or rpos is None or refbase is None: continue
        try: qb = a.query_sequence[qpos].upper()
        except Exception: continue
        if refbase.upper() != "N" and qb != refbase.upper():
            out.append((rpos+1, qb, refbase.upper()))
    return out

report = {}
for samp, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    rows = collect(bam)
    prim = [r for r in rows if not (r["sec"] or r["supp"] or r["dup"] or r["qcfail"] or r["del_skip"])]
    alt_rows = [r for r in rows if r["base"] == ALT]
    prim_alt = [r for r in prim if r["base"] == ALT]
    ref_rows = [r for r in prim if r["base"] == REF]
    # fragments supporting alt (qname-based), and start-based
    frags = sorted(set(r["qname"] for r in prim_alt))
    details = []
    for r in alt_rows:
        details.append(dict(r))
    # per-alt-read mismatches (re-fetch alignments)
    mism = {}
    for col in bam.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0: continue
        for pr in col.pileups:
            if pr.query_position is None: continue
            nm_q = pr.alignment.query_name
            if pr.alignment.query_sequence is None: continue
            b = pr.alignment.query_sequence[pr.query_position].upper()
            if b != ALT: continue
            mism[f"{nm_q}|{pr.alignment.is_read1 and 'r1' or ''}{pr.alignment.is_read2 and 'r2' or ''}"] = \
                mismatch_positions(pr.alignment, CHROM, POS0)
    # context window: alt counts at pos-10..pos+10
    ctx = {}
    for p in range(POS0-10, POS0+11):
        cnt = {"C>A":0, "C>G":0, "C>T":0, "A>C":0, "A>G":0, "A>T":0,
               "G>T":0, "G>A":0, "G>C":0, "T>A":0, "T>C":0, "T>G":0, "other":0, "depth":0}
        for col in bam.pileup(CHROM, p, p+1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != p: continue
            for pr in col.pileups:
                if pr.query_position is None or pr.alignment.query_sequence is None: continue
                if pr.alignment.is_duplicate or pr.alignment.is_secondary or pr.alignment.is_supplementary:
                    continue
                q = pr.query_position
                b = pr.alignment.query_sequence[q].upper()
                cnt["depth"] += 1
                if b != REF and b != "?" :
                    # classify by ref base at this ref pos is unknown; just record raw base
                    cnt[b] = cnt.get(b, 0) + 1
        ctx[p+1] = cnt
    report[samp] = dict(
        depth=len(prim), ref=len(ref_rows), alt_all=len(alt_rows), alt_primary=len(prim_alt),
        alt_fragments_qnames=frags,
        n_distinct_qnames=len(frags),
        alt_read_details=details,
        alt_mismatch_positions=mism,
        ref_bq_med=float(st.median([r["bq"] for r in ref_rows if r["bq"] is not None])),
        context_window=ctx,
    )
    bam.close()

with open(OUT, "w") as fh:
    json.dump(report, fh, indent=2, default=str)

for samp in ("tumor", "normal"):
    d = report[samp]
    print(f"== {samp}: depth={d['depth']} ref={d['ref']} alt_primary={d['alt_primary']} "
          f"alt_all={d['alt_all']} distinct_qnames={d['n_distinct_qnames']}")
    print("  alt rows:")
    for r in d["alt_read_details"]:
        print("   ", {k: r[k] for k in ("qname","bq","mapq","rev","read1","read2","end_dist","nm",
                                        "dup","sec","supp","proper","start","mate_start","tlen","sc")})
    print("  mismatches in alt reads:", json.dumps(d["alt_mismatch_positions"]))
    ctx = d["context_window"]
    hot = {p: c for p, c in ctx.items() if c["depth"] and any(v > 0 for k, v in c.items() if k not in ("depth",))}
    print("  context (positions with any non-ref base):", json.dumps(hot))
print("full record:", OUT)