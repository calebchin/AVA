#!/usr/bin/env python
"""VAR0136 extra read-level features (my modified copy; shared extractor untouched).

Derived from scripts/extract_pileup_features.py. Changes vs the shared script:
  - sys.path points at the shared scripts dir for bam_access (copy lives elsewhere)
  - mate-pair analysis: are alt-fragment pairs counted twice (overlapping mates)?
  - local sequence context (+/-8bp consensus ref bases, homopolymer check)
  - mismatch positions per read parsed from MD; mismatches in +/-60bp window
  - ref-read NM distribution (are ref-read mismatches comparable?)
  - read1/read2 split of alt reads; other-base reads listed
"""
import json, os, sys, statistics as st
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr10", 1363721
REF, ALT = "G", "A"
PO0 = POS1 - 1
FL = 120       # fetch flank
MMWIN = 60     # window in which we count non-variant mismatches


def parse_md(md):
    """Return list of 0-based reference offsets (from read's ref start) where MD shows a base mismatch."""
    out, pos, i = [], 0, 0
    while i < len(md):
        c = md[i]
        if c.isdigit():
            j = i
            while j < len(md) and md[j].isdigit():
                j += 1
            pos += int(md[i:j]); i = j
        elif c == "^":
            j = i + 1
            while j < len(md) and not md[j].isdigit():
                j += 1
            out.append(("del", pos)); pos += (j - i - 1); i = j
        else:
            out.append((c.lower(), pos)); pos += 1; i += 1
    return out


def profile(bam, tag):
    lo0, hi0 = PO0 - FL, POS1 + FL
    # consensus ref sequence across window
    cols = {}
    for col in bam.pileup(CHROM, lo0, hi0, truncate=False, stepper="nofilter",
                          max_depth=1000, min_base_quality=0):
        b = {}
        for pr in col.pileups:
            aln = pr.alignment
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            bq = int(aln.query_qualities[qp]) if aln.query_qualities is not None else 0
            base = aln.query_sequence[qp].upper()
            b[base] = b.get(base, 0) + max(bq, 1)
        cols[col.reference_pos] = max(b.items(), key=lambda kv: kv[1])[0] if b else None

    ctx_pm8 = "".join(cols.get(PO0 + d, "?") for d in range(-8, 9))
    ctx_pm5 = "".join(cols.get(PO0 + d, "?") for d in range(-5, 6))
    hp_max, run = 1, 1
    for i in range(1, len(ctx_pm5)):
        run = run + 1 if (ctx_pm5[i] == ctx_pm5[i - 1] and ctx_pm5[i] != "?") else 1
        hp_max = max(hp_max, run)

    frag_start_col = None

    raw = list(bam.fetch(CHROM, lo0, hi0))
    prim = [a for a in raw if not (a.is_secondary or a.is_supplementary
                                   or a.is_duplicate or a.is_qcfail or a.is_unmapped)]
    alt_hits, ref_hits, oth_hits, dup_alt_hits = [], [], [], []
    for aln in prim:
        try:
            pairs = aln.get_aligned_pairs()
        except Exception:
            continue
        hp = [p_ for p_ in pairs if p_[1] == PO0]
        q = hp[0][0] if (len(hp) == 1 and hp[0][0] is not None) else None
        if q is None:
            continue
        base = aln.query_sequence[q].upper() if aln.query_sequence else None
        bq = int(aln.query_qualities[q]) if aln.query_qualities is not None else None
        rec = dict(name=aln.query_name, base=base, bq=bq, mapq=int(aln.mapping_quality),
                   rev=aln.is_reverse, start=int(aln.reference_start),
                   end=int(aln.reference_end) if aln.reference_end else None,
                   read1=aln.is_read1, read2=aln.is_read2,
                   mate_start=(int(aln.next_reference_start)
                               if aln.next_reference_start >= 0 else None),
                   tlen=aln.template_length, dup=aln.is_duplicate)
        if base == ALT:
            alt_hits.append(rec)
        elif base == REF:
            ref_hits.append(rec)
        else:
            oth_hits.append(rec)
    # raw fetch pass includes duplicate-marked reads too
    for aln in raw:
        if not aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_unmapped:
            continue
        try:
            pairs = aln.get_aligned_pairs()
        except Exception:
            continue
        hp = [p_ for p_ in pairs if p_[1] == PO0]
        if len(hp) == 1 and hp[0][0] is not None:
            b = aln.query_sequence[hp[0][0]].upper() if aln.query_sequence else None
            if b == ALT:
                dup_alt_hits.append(dict(name=aln.query_name, rev=aln.is_reverse,
                                         start=int(aln.reference_start),
                                         mate_start=aln.next_reference_start,
                                         tlen=aln.template_length, read1=aln.is_read1))

    qnames, both_mates_alt = {}, 0
    for r in alt_hits:
        qnames.setdefault(r["name"], []).append(r)
    both_mates_alt = sum(1 for v in qnames.values() if len(v) > 1)

    alt_mm_map, alt_mm_win, ref_mm_win, ref_nm = [], [], [], []
    for aln in raw:
        if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
            continue
        if aln.reference_start is None or aln.reference_end is None:
            continue
        if aln.reference_end <= PO0 or aln.reference_start > PO0:
            continue
        try:
            md = aln.get_tag("MD")
        except KeyError:
            md = None
        nwin = 0
        if md:
            for kind, off in parse_md(md):
                rp = aln.reference_start + off
                if abs(rp - PO0) <= MMWIN:
                    nwin += 1
            if aln.query_name in qnames:
                alt_mm_map.append(dict(name=aln.query_name, rev=aln.is_reverse,
                                       dup=aln.is_duplicate, read1=aln.is_read1,
                                       md=md, mism_in_win=nwin))
                alt_mm_win.append(nwin)
            else:
                ref_mm_win.append(nwin)
        else:
            ref_mm_win.append(None) if aln.query_name not in qnames else alt_mm_win.append(None)
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            nm = None
        if aln.query_name not in qnames and nm is not None:
            ref_nm.append(nm)

    # how far apart are the 4 alt fragment starts / TLENs
    frag_info = [dict(name=r["name"], start=r["start"], tlen=r["tlen"],
                      mate_start=r["mate_start"], rev=r["rev"], read1=r["read1"],
                      dup=r["dup"], bq=r["bq"]) for r in alt_hits]
    n_unique_frag_qname = len(qnames)
    starts = sorted({r["start"] for r in alt_hits})
    return dict(tag=tag, ref_context_pm8=ctx_pm8, ref_context_pm5=ctx_pm5,
                max_homopolymer_run_pm5=hp_max,
                alt_reads=frag_info, dup_marked_alt_reads=dup_alt_hits,
                other_base_reads=oth_hits,
                n_alt_reads=len(alt_hits), n_unique_alt_fragments=n_unique_frag_qname,
                n_alt_both_mates=both_mates_alt,
                alt_read1=sum(1 for r in alt_hits if r["read1"]),
                alt_read2=sum(1 for r in alt_hits if r["read2"]),
                alt_frag_starts=starts,
                alt_mm_in_window=dict(n=len(alt_mm_win),
                                      mean=round(st.mean([v for v in alt_mm_win if v is not None]), 2)
                                      if any(v is not None for v in alt_mm_win) else None,
                                      max=max([v for v in alt_mm_win if v is not None])
                                      if any(v is not None for v in alt_mm_win) else None),
                alt_mm_detail=alt_mm_map,
                ref_mm_in_window=dict(n=len(ref_mm_win),
                                      mean=round(st.mean([v for v in ref_mm_win if v is not None]), 2)
                                      if any(v is not None for v in ref_mm_win) else None,
                                      median=round(float(st.median([v for v in ref_mm_win if v is not None])), 2)
                                      if any(v is not None for v in ref_mm_win) else None,
                                      max=max([v for v in ref_mm_win if v is not None])
                                      if any(v is not None for v in ref_mm_win) else None),
                ref_nm=dict(n=len(ref_nm), mean=round(st.mean(ref_nm), 3) if ref_nm else None,
                            median=round(float(st.median(ref_nm)), 3) if ref_nm else None,
                            max=max(ref_nm) if ref_nm else None),
                n_ref_reads=len(ref_hits), n_other=len(oth_hits))


def main():
    bt = bam_access.open_tumor()
    t = profile(bt, "tumor"); bt.close()
    bn = bam_access.open_normal()
    n = profile(bn, "normal"); bn.close()
    out = dict(chrom=CHROM, pos=POS1, ref=REF, alt=ALT, tumor=t, normal=n)
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0136/evidence_extra.json", "w") as fh:
        json.dump(out, fh, indent=2)
    for s in (t, n):
        print(f"== {s['tag']}: alt={s['n_alt_reads']} uniqueFrags={s['n_unique_alt_fragments']} "
              f"bothMatesAlt={s['n_alt_both_mates']} r1={s['alt_read1']} r2={s['alt_read2']} other={s['n_other']} ref={s['n_ref_reads']}")
        print(f"   ctx(+/-8)={s['ref_context_pm8']}  ctx(+/-5)={s['ref_context_pm5']} hp_run={s['max_homopolymer_run_pm5']}")
        print(f"   altFragStarts={s['alt_frag_starts']}")
        print(f"   altMMinWin mean={s['alt_mm_in_window']['mean']} max={s['alt_mm_in_window']['max']}")
        print(f"   refMMinWin mean={s['ref_mm_in_window']['mean']} med={s['ref_mm_in_window'].get('median')} max={s['ref_mm_in_window']['max']} refNM med={s['ref_nm']['median']} max={s['ref_nm']['max']}")
        for r in s["alt_reads"]:
            print(f"   ALT {r['name']} rev={r['rev']} dup={r['dup']} r1={r['read1']} bq={r['bq']} start={r['start']} mate={r['mate_start']} tlen={r['tlen']}")
        for r in s["dup_marked_alt_reads"]:
            print(f"   DUPALT {r['name']} rev={r['rev']} r1={r['read1']} start={r['start']} mate={r['mate_start']}")
        if s["other_base_reads"]:
            print(f"   OTHER-base: {s['other_base_reads']}")


if __name__ == "__main__":
    main()