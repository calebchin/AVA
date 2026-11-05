#!/usr/bin/env python
"""Additional read-level features for VAR0057 chr4:114651204 A>T (my own copy).
Adds: read1/read2 flags, exact in-read position (query pos / read length),
ref-read NM comparison at same site, mismatch pattern of alt reads, mate info,
and a +/-3bp neighborhood of 'other' bases (context artifact check)."""
import os, sys, json, statistics as st, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS = "chr4", 114651204
P0 = POS - 1
REF, ALT = "A", "T"
out = {}

def collect(bam):
    rows = []
    for col in bam.pileup(CHROM, P0, P0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != P0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            qp = pr.query_position
            if qp is None or a.query_sequence is None:
                rows.append(dict(kind="del"))
                continue
            qlen = a.query_length or len(a.query_sequence)
            bq = int(a.query_qualities[qp]) if a.query_qualities is not None else None
            try:
                nm = int(a.get_tag("NM"))
            except KeyError:
                nm = None
            rows.append(dict(base=a.query_sequence[qp].upper(), bq=bq,
                             mapq=int(a.mapping_quality), rev=bool(a.is_reverse),
                             qp=qp, qlen=qlen, frac=round(qp/(qlen-1), 3),
                             nm=nm, r1=bool(a.is_read1), r2=bool(a.is_read2),
                             start=int(a.reference_start), end=int(a.reference_end),
                             cig=a.cigarstring, tlen=abs(a.template_length) if a.template_length is not None else None))
    return rows

def mism_positions(a, qp):
    """positions (query index) of mismatches vs ref for the alt read; relative to variant qp"""
    rels = []
    for pa in a.get_aligned_pairs(matches_only=False):
        r, q = pa
        if r is None or q is None:
            continue
        try:
            b = a.query_sequence[q].upper()
        except (IndexError, TypeError):
            continue
        try:
            rb = a.get_reference_sequence()[r].upper()
        except (IndexError, TypeError):
            continue
        if b != rb:
            rels.append(q - qp)
    return rels

tumor_rows = collect(bam_access.open_tumor())
norm_rows = collect(bam_access.open_normal())

def summarize(rows, name):
    prim = [r for r in rows if r.get("base")]
    alt = [r for r in prim if r["base"] == ALT]
    ref = [r for r in prim if r["base"] == REF]
    oth = [r for r in prim if r["base"] not in (REF, ALT)]
    d = {}
    d[name + "_alt_detail"] = [dict(bq=r["bq"], mapq=r["mapq"], strand="-" if r["rev"] else "+",
                                    read1=r["r1"], read2=r["r2"], qp=r["qp"], qlen=r["qlen"],
                                    frac=r["frac"], nm=r["nm"], start=r["start"],
                                    cigar=r["cig"][:40], tlen=r["tlen"]) for r in alt]
    d[name + "_ref_nm"] = dict(n=len(ref), mean=round(st.mean([r["nm"] for r in ref if r["nm"] is not None]), 2),
                               median=st.median([r["nm"] for r in ref if r["nm"] is not None]),
                               p90=None)
    nms = sorted(r["nm"] for r in ref if r["nm"] is not None)
    d[name + "_ref_nm"]["p90"] = nms[int(0.9*len(nms))]
    d[name + "_ref_frac_pos"] = dict(median=st.median([r["frac"] for r in ref]))
    d[name + "_alt_frac_pos"] = sorted([r["frac"] for r in alt])
    d[name + "_strand_fwd_total"] = sum(1 for r in prim if not r["rev"])
    d[name + "_strand_rev_total"] = sum(1 for r in prim if r["rev"])
    d[name + "_r1_fwd"] = sum(1 for r in prim if r["r1"] and not r["rev"])
    d[name + "_r2_rev"] = sum(1 for r in prim if r["r2"] and r["rev"])
    return d

out.update(summarize(tumor_rows, "tumor"))
out.update(summarize(norm_rows, "normal"))

# mismatch pattern of alt reads in tumor
bf = bam_access.open_tumor()
alt_reads = []
for col in bf.pileup(CHROM, P0, P0 + 1, truncate=True, stepper="nofilter", max_depth=1000000,
                     min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != P0:
        continue
    for pr in col.pileups:
        a = pr.alignment
        qp = pr.query_position
        if qp is None or a.query_sequence is None:
            continue
        if a.query_sequence[qp].upper() == ALT and not (a.is_secondary or a.is_supplementary or a.is_duplicate):
            rels = mism_positions(a, qp)
            # base identities at mismatched positions
            ident = []
            for r, q in a.get_aligned_pairs(matches_only=False):
                if r is None or q is None or q == qp:
                    continue
                try:
                    if a.query_sequence[q].upper() != a.get_reference_sequence()[r].upper():
                        ident.append(f"{a.query_sequence[q].upper()}@q{q-qp}r{r-P0}")
                except Exception:
                    pass
            def _bq_at_mis():
                vals = []
                for r, q in a.get_aligned_pairs():
                    if r is None or q is None or q == qp:
                        continue
                    try:
                        if a.query_sequence[q].upper() != a.get_reference_sequence()[r].upper():
                            vals.append(int(a.query_qualities[q]))
                    except (IndexError, TypeError):
                        continue
                return vals
            alt_reads.append(dict(name=a.query_name, bq=int(a.query_qualities[qp]),
                                  mapq=int(a.mapping_quality), qp=qp, qlen=a.query_length,
                                  nm=int(a.get_tag("NM")) if a.has_tag("NM") else None,
                                  n_mis=len(rels), rel_mis=rels, ident=ident[:12],
                                  bq_at_mis=_bq_at_mis(), is_rev=a.is_reverse, start=int(a.reference_start)))
out["tumor_alt_read_mismatch_detail"] = alt_reads
bf.close()

# neighborhood scan: counts of each base +/- 3bp in tumor (context) — cheap error-profile check
bf = bam_access.open_tumor()
for delta in (-3, -2, -1, 1, 2, 3):
    p = P0 + delta
    cnt = collections.Counter()
    try:
        for col in bf.pileup(CHROM, p, p+1, truncate=True, stepper="nofilter", max_depth=1000000,
                             min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != p:
                continue
            for pr in col.pileups:
                qp = pr.query_position
                if qp is None or pr.alignment.query_sequence is None:
                    continue
                cnt[pr.alignment.query_sequence[qp].upper()] += 1
    except Exception as e:
        cnt = {"err": str(e)}
    out[f"tumor_pos{delta}"] = dict(cnt.most_common())
bf.close()

json.dump(out, open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0057/extra.json", "w"), indent=2, default=str)
print(json.dumps(out, indent=2, default=str))