#!/usr/bin/env python
"""CUSTOM extractor copy for VAR0064 (chr1:13372097 C>T).
Modified from scripts/extract_pileup_features.py (shared original untouched).
Additions vs the original:
  * ref-read NM distribution and ref base-quality spread (comparator for alt reads)
  * per-alt-read local sequence context (+/-10 bp around the variant base) + quals
  * per-alt-read mismatch (ref_pos, alt_base, ref_base) list to detect correlated misalignments
  * mate corroboration: does the mate of an alt-supporting read also cover the site,
    and which base does it show?
  * read-length / qpos geometry, mate positions
Writes only to runs/VAR0064/evidence.json.
"""
import json, statistics as st
import pysam  # noqa: F401
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr1", 13372097, "C", "T"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0064/custom_features.json"


def softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def mismatch_list(aln):
    """[(ref_pos, query_base, ref_base)] for mismatches inside aligned blocks."""
    out = []
    ref = aln.get_reference_sequence().upper()
    qseq = (aln.query_sequence or "").upper()
    rpos = aln.reference_start
    qoff = 0
    for op, ln in (aln.cigartuples or []):
        if op in (0, 7, 8):
            ro = rpos - aln.reference_start
            for i in range(ln):
                rb = ref[ro + i] if ro + i < len(ref) else "N"
                qb = qseq[qoff + i] if qoff + i < len(qseq) else "N"
                if qb != rb:
                    out.append((rpos + i, qb, rb))
            rpos += ln
            qoff += ln
        elif op in (2, 3):
            rpos += ln
        elif op == 1:
            qoff += ln
        elif op == 4:
            qoff += ln
    return out


def query_offset_at(aln, target0):
    """query offset that aligns to reference position target0, or None."""
    qoff = 0
    rpos = aln.reference_start
    for op, ln in (aln.cigartuples or []):
        if op == 4:
            qoff += ln
        elif op in (0, 7, 8):
            if rpos <= target0 < rpos + ln:
                return qoff + (target0 - rpos)
            rpos += ln
            qoff += ln
        elif op == 1:
            qoff += ln
        elif op in (2, 3):
            rpos += ln
    return None


def base_at(aln, target0):
    qo = query_offset_at(aln, target0)
    if qo is None or aln.query_sequence is None or qo >= len(aln.query_sequence):
        return None
    b = aln.query_sequence[qo].upper()
    bq = int(aln.query_qualities[qo]) if aln.query_qualities is not None else None
    return b, bq


def full_profile(bam):
    col_reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            r = dict(base=None, bq=None, mapq=int(aln.mapping_quality), rev=aln.is_reverse,
                     nm=None, softclip=softclip_len(aln), dup=aln.is_duplicate,
                     sec=aln.is_secondary or aln.is_supplementary, qcfail=aln.is_qcfail,
                     start=int(aln.reference_start), qpos=qpos,
                     qlen=aln.query_length or (len(aln.query_sequence) if aln.query_sequence else None),
                     name=aln.query_name, mate_pos=aln.next_reference_start,
                     del_skip=(qpos is None))
            if qpos is not None and aln.query_sequence is not None:
                r["base"] = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    r["bq"] = int(aln.query_qualities[qpos])
                r["end_dist"] = min(qpos, (r["qlen"] or 0) - 1 - qpos)
            try:
                r["nm"] = int(aln.get_tag("NM"))
            except KeyError:
                pass
            col_reads.append(r)

    prim = [r for r in col_reads if not (r["sec"] or r["dup"] or r["qcfail"] or r["del_skip"])]
    ref_r = [r for r in prim if r["base"] == REF]
    alt_r = [r for r in prim if r["base"] == ALT]
    nm_ref = [r["nm"] for r in ref_r if r["nm"] is not None]
    nm_alt = [r["nm"] for r in alt_r if r["nm"] is not None]

    # full records for alt reads (context + mismatches + mates)
    context, mate_alt = [], []
    seen = set()
    for aln in bam.fetch(CHROM, POS0 - 2, POS0 + 3):
        if aln.query_name in seen or aln.is_secondary or aln.is_supplementary:
            continue
        b = base_at(aln, POS0)
        if b is None or b[0] != ALT:
            continue
        seen.add(aln.query_name)
        qp = query_offset_at(aln, POS0)
        qseq = aln.query_sequence or ""
        lo, hi = max(0, qp - 10), min(len(qseq), qp + 11)
        mm = mismatch_list(aln)
        context.append(dict(name=aln.query_name, rev=aln.is_reverse, mapq=int(aln.mapping_quality),
                            qlen=len(qseq), qpos=qp, start=int(aln.reference_start),
                            ctx=qseq[lo:hi],
                            ctx_qual=[int(aln.query_qualities[i]) for i in range(lo, hi)] if aln.query_qualities is not None else None,
                            mism=[(p, q, r) for p, q, r in mm], n_mism=len(mm)))

    ref_bqs = sorted(r["bq"] for r in ref_r if r["bq"] is not None)

    # mate corroboration from the pileup column itself: the mate of an alt-supporting
    # read, if it also covers the site, appears as another record with the same name.
    by_name = {}
    for r in col_reads:
        by_name.setdefault(r["name"], []).append(r)
    mate_alt = []
    for r in alt_r:
        sibs = [s for s in by_name.get(r["name"], []) if s is not r]
        if sibs:
            for s in sibs:
                mate_alt.append(dict(aln_name=r["name"], mate_start=s["start"],
                                     mate_rev=s["rev"], mate_dup=s["dup"],
                                     mate_sec=s["sec"], mate_base=s["base"],
                                     mate_bq=s["bq"], mate_mapq=s["mapq"],
                                     mate_nm=s["nm"], note="mate_in_column"))
        else:
            mate_alt.append(dict(aln_name=r["name"], mate_name=None, mate_base=None,
                                 note="mate_does_not_cover_site"))
    return dict(prim_depth=len(prim), n_ref=len(ref_r), n_alt=len(alt_r),
                nm_ref=dict(n=len(nm_ref), mean=round(st.mean(nm_ref), 2), med=st.median(nm_ref),
                            min=min(nm_ref), max=max(nm_ref)) if nm_ref else None,
                nm_alt=dict(n=len(nm_alt), mean=round(st.mean(nm_alt), 2), med=st.median(nm_alt),
                            min=min(nm_alt), max=max(nm_alt)) if nm_alt else None,
                ref_bq=dict(n=len(ref_bqs), min=min(ref_bqs), med=st.median(ref_bqs)) if ref_bqs else None,
                ref_mapq_med=st.median([r["mapq"] for r in ref_r]) if ref_r else None,
                alt_rows=[dict(bq=r["bq"], mapq=r["mapq"], rev=r["rev"], end_dist=r.get("end_dist"),
                               qlen=r["qlen"], start=r["start"], nm=r["nm"], softclip=r["softclip"],
                               name=r["name"], qpos=r["qpos"], mate_pos=r["mate_pos"]) for r in alt_r],
                read_len_med=st.median([r["qlen"] for r in prim if r["qlen"]]) if prim else None,
                context=context)


out = {"variant_id": "VAR0064", "custom": "VAR0064_extractor.py (copy of extract_pileup_features.py + extras)",
       "locus": f"{CHROM}:{POS1}", "tumor": None, "normal": None}
bt = bam_access.open_tumor()
out["tumor"] = full_profile(bt)
bt.close()
bn = bam_access.open_normal()
out["normal"] = full_profile(bn)
bn.close()
with open(OUT, "w") as fh:
    json.dump(out, fh, indent=2)
print("custom report written")