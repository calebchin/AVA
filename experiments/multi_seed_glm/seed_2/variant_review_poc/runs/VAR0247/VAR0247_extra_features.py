#!/usr/bin/env python
"""VAR0247: extra read-level features derived from my modified extractor copy.
Adds: ref-read NM background, per-alt-read read1/2 + mate overlap, indel proximity,
homopolymer context, window mismatch clustering, cycle position, local pileup."""
import json, os, sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS, REF, ALT = "chr14", 99883204, "G", "T"
POS0 = POS - 1
WIN = 60  # window for local mismatch context

def collect(bam):
    reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            reads.append((a, pr))
    return reads

def getseq(a):
    return a.query_sequence

def full(a, pr):
    q = pr.query_position
    qlen = a.query_length or (len(a.query_sequence) if a.query_sequence else None)
    return dict(
        qpos=q, qlen=qlen,
        base=(a.query_sequence[q].upper() if q is not None and a.query_sequence else None),
        bq=(int(a.query_qualities[q]) if q is not None and a.query_qualities else None),
        rev=a.is_reverse, r1=a.is_read1, r2=a.is_read2,
        mq=a.mapping_quality,
        start=a.reference_start, end=a.reference_end,
        mate_start=(a.next_reference_start if a.next_reference_id >= 0 else None),
        mate_rev=a.mate_is_reverse,
        tlen=a.template_length,
        cig=[(op, l) for op, l in (a.cigartuples or [])],
        cigar=a.cigarstring,
    )

out = {"chrom": CHROM, "pos": POS, "ref": REF, "alt": ALT}
tum = collect(bam_access.open_tumor())
nrm = collect(bam_access.open_normal())

def summarize(reads):
    rows = [dict(full(a, pr), nm=(int(a.get_tag("NM")) if a.has_tag("NM") else None)) for a, pr in reads]
    prim = [r for r in rows if not (r["rev"] and False)]  # keep all; filter flags separately
    return rows

trows = [dict(full(a, pr), nm=(int(a.get_tag("NM")) if a.has_tag("NM") else None), dup=a.is_duplicate, sec=a.is_secondary, supp=a.is_supplementary, qc=a.is_qcfail) for a, pr in tum]
nrows = [dict(full(a, pr), nm=(int(a.get_tag("NM")) if a.has_tag("NM") else None)) for a, pr in nrm]

# primary, non-del reads carrying ref or alt
def primary(r):
    return not (r["dup"] or r["sec"] or r["supp"] or r["qc"] or r["base"] is None)

tprim = [r for r in trows if primary(r)]
tref = [r for r in tprim if r["base"] == REF]
talt = [r for r in tprim if r["base"] == ALT]

res = {}
res["tumor_primary_n"] = len(tprim)
res["tumor_ref_n"] = len(tref)
res["tumor_alt_n"] = len(talt)
res["ref_nm_dist"] = {k: sum(1 for r in tref if r["nm"] == k) for k in sorted({r["nm"] for r in tref})}
res["alt_nm_dist"] = {k: sum(1 for r in talt if r["nm"] == k) for k in sorted({r["nm"] for r in talt})}
res["ref_nm_median"] = st.median([r["nm"] for r in tref])
res["ref_frac_nm_ge3"] = round(sum(1 for r in tref if (r["nm"] or 0) >= 3) / len(tref), 3)

# homopolymer / context: consensus sequence around locus from ref reads
cons = []
for off in range(-60, 61):
    p = POS0 + off
    from collections import Counter
    c = Counter()
    for a, pr in tum:
        # use aligned pairs to fetch base at p
        try:
            b = a.get_aligned_pairs()[0]  # dummy
        except Exception:
            pass
    # simpler: fetch via reads' query pos
    cnt = Counter()
    for r, (a, pr) in zip(trows, tum):
        if not primary(r):
            continue
        for qp, rp in a.get_aligned_pairs(matches_only=True):
            if rp == p:
                cnt[a.query_sequence[qp].upper()] += 1
                break
    cons.append((off, cnt.most_common()))
res["context_pm10"] = [(off, dict(c)) for off, c in cons if -10 <= off <= 10]
cons_idx = {off: mc for off, mc in cons}

# per-alt-read deep dive
alt_detail = []
for r, (a, pr) in zip(trows, tum):
    if r["base"] != ALT or not primary(r):
        continue
    q, qlen = r["qpos"], r["qlen"]
    # cycle from read start (forward orientation)
    cycle = (q + 1) if not r["rev"] else (qlen - q)
    # indels within 10bp of variant position
    indel_near = []
    rp = r["start"]
    for op, l in r["cig"]:
        if op in (0, 7, 8):
            rp += l
        elif op == 1:
            if abs(rp - POS0) <= 10:
                indel_near.append(("I", l, rp))
        elif op == 2:
            if abs(rp - POS0) <= 10:
                indel_near.append(("D", l, rp))
            rp += l
        elif op == 4:
            pass
    # count mismatches vs ref consensus in +/-30bp window on this read
    mm = []
    for qp, rp2 in a.get_aligned_pairs(matches_only=True):
        if abs(rp2 - POS0) <= 30:
            ccons = cons_idx[rp2 - POS0]
            if not ccons:
                continue
            if a.query_sequence[qp].upper() != ccons[0][0]:
                mm.append((rp2, a.query_sequence[qp].upper(), ccons[0][0]))
    alt_detail.append(dict(
        strand=("-" if r["rev"] else "+"), r1=r["r1"], r2=r["r2"],
        qpos=q, qlen=qlen, cycle=cycle, bq=r["bq"], mq=r["mq"], nm=r["nm"],
        start=r["start"], end=r["end"], mate_start=r["mate_start"], mate_rev=r["mate_rev"],
        tlen=r["tlen"], cigar=r["cigar"], indel_near=indel_near,
        window_mm_n=len(mm), window_mm=mm))

res["alt_detail"] = alt_detail

# strand counts of ref reads and window mismatch counts ref vs alt
res["ref_fwd"] = sum(1 for r in tref if not r["rev"])
res["ref_rev"] = sum(1 for r in tref if r["rev"])

# local pileup mismatches in window among all tumor primary reads (artifact halo check)
halo = []
for off in range(-60, 61):
    p = POS0 + off
    if p == POS0:
        continue
    nonref = 0
    tot = 0
    for a, pr in tum:
        ok = not (a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail)
        if not ok:
            continue
        for qp, rp in a.get_aligned_pairs(matches_only=True):
            if rp == p:
                tot += 1
                if a.query_sequence[qp].upper() != cons_idx.get(off, [([],None)])[0][0] if cons_idx.get(off) else None:
                    nonref += 1
                break
    halo.append((off, tot, nonref))
res["window_halo"] = [dict(off=off, tot=tot, nonref=nr) for off, tot, nr in halo]

# normal: alt count sanity + context consensus match
res["normal_primary_n"] = sum(1 for r in nrows if r["base"] is not None)

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0247/extra_features.json", "w") as fh:
    json.dump(res, fh, indent=2)
print(json.dumps({k: v for k, v in res.items() if k != "context_10bp"}, indent=2))
print("CONTEXT ±10:", [(off, c) for off, c in res["context_pm10"]])