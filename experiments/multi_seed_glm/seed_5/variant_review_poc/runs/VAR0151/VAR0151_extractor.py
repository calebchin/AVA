#!/usr/bin/env python
"""VAR0151 custom extractor (copy of shared extract_pileup_features.py + extra views).

Changes vs shared script:
- ref-read NM / soft-clip distribution (baseline for mismatch burden comparison)
- window context: alt/non-ref counts at chr20:4536757..4536767 plus tumor alt reads'
  mismatch positions (are the alt reads clean except at the variant?)
- fragment pairing of tumor alt reads: qname, mate start, overlap with mate
- per-alt-read full detail incl. query length and all bases at variant in mate read
Everything else identical to the shared script; reads only alignment files via bam_access.
"""
import os, sys, json, statistics as st
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr20", 4536762, "C", "A"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0151/evidence.json"

def agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3), median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))

def softclip(aln):
    return sum(l for op, l in (aln.cigartuples or []) if op == 4)

def scan(bam, label):
    rows = []
    for aln in bam.fetch(CHROM, POS0 - 1, POS0 + 1):
        q = aln.get_aligned_pairs()
        seq, quals = aln.query_sequence, aln.query_qualities
        qpos = None
        for qp, rp in q:
            if rp == POS0:
                qpos = qp
                break
        base = bq = None
        if qpos is not None and seq is not None:
            base = seq[qpos].upper()
            if quals is not None:
                bq = int(quals[qpos])
        rows.append(dict(
            base=base, bq=bq, qpos=qpos,
            mapq=int(aln.mapping_quality), rev=bool(aln.is_reverse),
            start=int(aln.reference_start), end=int(aln.reference_end),
            qlen=aln.query_length or (len(seq) if seq else None),
            rlen=int(aln.infer_read_length() or 0),
            nm=(lambda t: t if t is not None else None)((lambda d: d.get("NM"))(dict(zip(aln.get_tags(), [t[1] for t in aln.get_tags()])) ) if aln.get_tags() else None),
            tags={t[0]: t[1] for t in aln.get_tags()},
            softclip=softclip(aln),
            dup=bool(aln.is_duplicate), sec=bool(aln.is_secondary), supp=bool(aln.is_supplementary),
            qcfail=bool(aln.is_qcfail),
            proper=bool(aln.is_proper_pair),
            mate_start=(int(aln.next_reference_start) if aln.next_reference_start is not None else None),
            name=aln.query_name,
        ))
    prim = [r for r in rows if not (r["sec"] or r["supp"] or r["dup"] or r["qcfail"]) and r["base"] is not None]
    ref_r = [r for r in prim if r["base"] == REF]
    alt_r = [r for r in prim if r["base"] == ALT]
    oth = [r for r in prim if r["base"] not in (REF, ALT)]
    rep = dict(label=label, total=len(rows), primary=len(prim), ref=len(ref_r), alt=len(alt_r), other=len(oth),
               ref_nm=agg([r["tags"].get("NM") for r in ref_r]),
               ref_softclip_gt0=sum(1 for r in ref_r if r["softclip"] > 0),
               ref_mapq_lt20=sum(1 for r in ref_r if r["mapq"] < 20),
               alt_read_names=sorted({r["name"] for r in alt_r}),
               alt_starts=sorted({r["start"] for r in alt_r}),
               alt_qpos=[r["qpos"] for r in alt_r],
               alt_rlen=[r["rlen"] for r in alt_r],
               alt_mate_start=[r["mate_start"] for r in alt_r],
               alt_nm=[r["tags"].get("NM") for r in alt_r],
               alt_bq=[r["bq"] for r in alt_r],
               alt_dist_to_end=[min(r["qpos"], (r["qlen"] or 1) - 1 - r["qpos"]) if r["qpos"] is not None else None for r in alt_r],
               other_bases=Counter(r["base"] for r in oth))
    return rep, rows

def window_alt_counts(bam, label, half=5):
    """Count non-ref bases on primary non-dup reads across POS-5..POS+5 window."""
    out = {}
    for p in range(POS1 - half, POS1 + half + 1):
        p0 = p - 1
        counts = {"ref": 0, "nonref": 0}
        for aln in bam.fetch(CHROM, p0, p0 + 1):
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            seq, ref_seq = aln.query_sequence, None
            if seq is None:
                continue
            for qp, rp in aln.get_aligned_pairs():
                if rp == p0 and qp is not None:
                    counts["nonref" if seq[qp].upper() != REF.upper() else "ref"] += 1
                    break
        out[p] = counts
    return dict(label=label, window=out)

def mismatch_positions(bam, label, names):
    """For reads whose name is in `names`, list mismatch positions vs ref using MD/NM."""
    detail = {}
    for aln in bam.fetch(CHROM, POS0 - 150, POS0 + 150):
        if aln.query_name not in names:
            continue
        tags = {t[0]: t[1] for t in aln.get_tags()}
        md = tags.get("MD")
        mism = []
        if md:
            # parse MD string into mismatch offset list
            import re
            off = 0
            for tok in re.findall(r"\d+|[A-Z]|\^[A-Z]+", md):
                if tok[0].isdigit():
                    off += int(tok)
                elif tok[0] == "^":
                    off += len(tok) - 1
                else:
                    mism.append((off, tok)); off += 1
        detail[f"{label}:{aln.query_name}:{'+/' if not aln.is_reverse else '-/'}{int(aln.reference_start)}"] = dict(
            md=md, nm=tags.get("NM"), mism_at_ref_pos=[POS0 - int(aln.reference_start) + 1 if False else None],
            mismatch_offsets_from_read_start=mism,
            var_offset_from_start=(POS0 - int(aln.reference_start)))
    return detail

report = {}
bt = bam_access.open_tumor(); bn = bam_access.open_normal()
rep_t, rows_t = scan(bt, "tumor")
rep_n, rows_n = scan(bn, "normal")
report["tumor_extra"] = rep_t
report["normal_extra"] = rep_n
names_t = set(rep_t["alt_read_names"]) | set(rep_n["alt_read_names"])
report["alt_read_md_detail"] = mismatch_positions(bt, "tumor", names_t)
report["normal_read_md_detail"] = mismatch_positions(bn, "normal", names_n if (names_n := set(rep_n["alt_read_names"])) else names_t)
report["tumor_window"] = window_alt_counts(bt, "tumor")
report["normal_window"] = window_alt_counts(bn, "normal")
bt.close(); bn.close()

# merge into previously produced evidence.json (keep extractor output intact)
base = json.load(open(OUT))
base["custom_views"] = report
json.dump(base, open(OUT, "w"), indent=2)
print(json.dumps(report, indent=2)[:6000])