#!/usr/bin/env python
"""VAR0043 extra views: copy of the shared extractor plus additional
read-level diagnostics I judged relevant for a real-vs-artifact call.

Changes vs the shared script (scripts/extract_pileup_features.py):
  * ref-read NM baseline distribution (tumor + normal) to contextualize alt NM
  * per-read mismatch map from the MD tag: offsets of all mismatches relative
    to the variant position, for ref and alt reads
  * additional mismatches within +/-50 bp per alt read vs per ref read
    (misalignment / multi-mismatch cluster check)
  * indels (CIGAR I/D) within +/-10 bp of the locus
  * local consensus base and +/-5 bp context bases from the pileup
  * read-offset (query position) and read length of the alt base vs ref reads
    (cycle-position artifact check)
  * fragment-level check: distinct fragment QNAMEs among alt reads, and whether
    both mates of a fragment cover the locus (overlap double counting)
  * neighbor columns: count of reads at pos+1/pos-1 carrying non-consensus bases
Run with the same CLI as the shared script.
"""
import argparse, json, os, sys, statistics as st
from collections import Counter, defaultdict
import pysam
from scipy.stats import fisher_exact
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bam_access


def parse_md(md):
    """Yield offsets-of-substitutions (ref offset from read start, ref base) and deletion segments."""
    subs, dels = [], []
    i = 0
    num = ""
    while i < len(md):
        c = md[i]
        if c.isdigit():
            num += c; i += 1; continue
        if c == "^":
            j = i + 1
            d = ""
            while j < len(md) and md[j].isalpha():
                d += md[j]; j += 1
            dels.append((int(num) if num else 0, d))
            i = j; num = ""; continue
        if c.isalpha():
            subs.append((int(num) if num else 0, c.upper()))
            num = ""; i += 1; continue
        i += 1
    return subs, dels


def ref_to_query(cigartuples, ref_off):
    """Map a reference offset (from reference_start) to a query offset, or None if in del/skip."""
    r = 0; q = 0
    for op, l in cigartuples:
        if op in (0, 7, 8):  # M/=/X
            if r <= ref_off < r + l:
                return q + (ref_off - r)
            r += l; q += l
        elif op in (1, 4):   # I/S
            q += l
        elif op == 2:        # D
            if r <= ref_off < r + l:
                return None
            r += l
        elif op == 3:        # N
            if r <= ref_off < r + l:
                return None
            r += l
    return None


def profile(bam, chrom, pos1, ref, alt):
    pos0 = pos1 - 1
    ref = ref.upper(); alt = alt.upper()
    rows = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = bq = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    bq = int(aln.query_qualities[qpos])
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            try:
                md = aln.get_tag("MD")
            except KeyError:
                md = None
            ct = aln.cigartuples or []
            subs, dels = (parse_md(md) if md else ([], []))
            # mismatch offsets relative to the variant position
            mis_off = []
            for off, rb in subs:
                r_abs = aln.reference_start + off
                if r_abs == pos0:
                    mis_off.append(0)
                else:
                    mis_off.append(r_abs - pos0)
            extra_mis_50 = sum(1 for o in mis_off if o != 0 and abs(o) <= 50)
            extra_mis_any = sum(1 for o in mis_off if o != 0)
            end_dist = min(qpos, (aln.query_length or 0) - 1 - qpos) if qpos is not None else None
            # indel within +/-10 via reference_end span: simpler: any I/D op and read spans pos0
            read_spans = aln.reference_start <= pos0 < aln.reference_end
            indel_10 = 0
            if read_spans:
                r = aln.reference_start
                for op, l in ct:
                    if op in (1, 2):
                        if -10 <= r - pos0 <= 10:
                            indel_10 += 1
                        r += (l if op == 2 else 0)
                    elif op in (0, 7, 8, 3):
                        r += l
            rows.append(dict(
                qname=aln.query_name, base=base, bq=bq, mapq=int(aln.mapping_quality),
                is_rev=bool(aln.is_reverse), ref_start=int(aln.reference_start),
                ref_end=int(aln.reference_end or 0), qlen=int(aln.query_length or 0),
                qpos=qpos, nm=nm, md=md, mis_offsets=mis_off,
                extra_mis_50=extra_mis_50, extra_mis_any=extra_mis_any,
                indel_10=indel_10, softclip=sum(l for o, l in ct if o == 4),
                is_dup=bool(aln.is_duplicate), is_sec=bool(aln.is_secondary),
                is_supp=bool(aln.is_supplementary), mate_rev=bool(aln.mate_is_reverse),
                mate_start=int(aln.next_reference_start),
                proper=bool(aln.is_proper_pair), del_skip=(qpos is None),
                end_dist=end_dist))

    prim = [r for r in rows if not (r["is_sec"] or r["is_supp"] or r["is_dup"])]
    cov = [r for r in prim if not r["del_skip"]]
    ref_r = [r for r in cov if r["base"] == ref]
    alt_r = [r for r in cov if r["base"] == alt]
    oth_r = [r for r in cov if r["base"] not in (ref, alt)]

    out = dict(
        depth=len(cov), n_ref=len(ref_r), n_alt=len(alt_r), n_other=len(oth_r),
        other_bases=Counter(r["base"] for r in oth_r).most_common(),
        vaf=round(len(alt_r) / (len(ref_r) + len(alt_r)), 4) if cov else None,
        alt_f=sum(1 for r in alt_r if not r["is_rev"]), alt_r_=sum(1 for r in alt_r if r["is_rev"]),
        alt_frag_qnames=len({r["qname"] for r in alt_r}),
        alt_dup=len([r for r in rows if r["base"] == alt and r["is_dup"]]),
        alt_bq=sorted(r["bq"] for r in alt_r),
        ref_bq_med=st.median([r["bq"] for r in ref_r]) if ref_r else None,
        alt_mapq=sorted(r["mapq"] for r in alt_r),
        ref_nm=_agg([r["nm"] for r in ref_r]),
        alt_nm_sorted=sorted(r["nm"] for r in alt_r),
        ref_extra_mis50=_agg([r["extra_mis_50"] for r in ref_r]),
        alt_extra_mis50=_agg([r["extra_mis_50"] for r in alt_r]),
        ref_extra_mis_any=_agg([r["extra_mis_any"] for r in ref_r]),
        alt_extra_mis_any=_agg([r["extra_mis_any"] for r in alt_r]),
        alt_mis_offsets_all=sorted(r["mis_offsets"] for r in alt_r),
        alt_end_dist=sorted([r["end_dist"] for r in alt_r if r["end_dist"] is not None]),
        ref_end_dist=_agg([r["end_dist"] for r in ref_r]),
        alt_qpos_frac=_agg([round(safe_frac(r), 3) for r in alt_r]),
        ref_qpos_frac=_agg([round(safe_frac(r), 3) for r in ref_r]),
        alt_qlen=_agg([r["qlen"] for r in alt_r]),
        ref_qlen=_agg([r["qlen"] for r in ref_r]),
        indel_10_alt=sum(r["indel_10"] for r in alt_r),
        indel_10_ref=sum(r["indel_10"] for r in ref_r),
        alt_softclip=sum(r["softclip"] > 0 for r in alt_r),
        ref_softclip=sum(r["softclip"] > 0 for r in ref_r),
        # fragment-level: alt reads whose mate also covers the locus (potential overlap double count)
        alt_mate_covers=sum(1 for r in alt_r if r["mate_start"] <= pos0 < r["ref_end"]),
        alt_frag_detail=sorted({(r["qname"], "+" if not r["is_rev"] else "-", r["ref_start"], r["mate_start"]) for r in alt_r}),
    )
    n_fwd = sum(1 for r in ref_r if not r["is_rev"])
    if alt_r and ref_r:
        out["sb_p"] = round(float(fisher_exact([[out["alt_f"], out["alt_r_"]],
                                                [n_fwd, len(ref_r) - n_fwd]])[1]), 5)
    out["alt_read_detail"] = [
        dict(qname=r["qname"][:14], strand=("-" if r["is_rev"] else "+"), bq=r["bq"],
             mapq=r["mapq"], end_dist=r["end_dist"], qpos=r["qpos"], qlen=r["qlen"],
             nm=r["nm"], mis_offsets=r["mis_offsets"], extra50=r["extra_mis_50"],
             extra_any=r["extra_mis_any"], indel10=r["indel_10"],
             start=r["ref_start"], mate_start=r["mate_start"],
             mate_rev=r["mate_rev"], frag_dup=r["is_dup"])
        for r in alt_r]
    out["ref_read_detail_sample"] = [
        dict(qname=r["qname"][:14], strand=("-" if r["is_rev"] else "+"), bq=r["bq"],
             mapq=r["mapq"], nm=r["nm"], extra50=r["extra_mis_50"], extra_any=r["extra_mis_any"])
        for r in ref_r[:40]]
    return out


def _agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3), min=float(min(vals)), max=float(max(vals)))


def safe_frac(r):
    try:
        return (r["qpos"] + 1) / r["qlen"] if r["qpos"] is not None else None
    except Exception:
        return None


class _Tmp:
    pass


def context_bases(bam, chrom, pos1, radius=5):
    """Consensus base count per position in [pos-radius, pos+radius]."""
    pos0 = pos1 - 1
    lo, hi = pos0 - radius, pos0 + radius + 1
    out = {p: Counter() for p in range(lo, hi)}
    for col in bam.pileup(chrom, lo, hi, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if p in out:
            for pr in col.pileups:
                a = pr.alignment
                if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                    continue
                if pr.query_position is None or a.query_sequence is None:
                    continue
                out[p][a.query_sequence[pr.query_position].upper()] += 1
    return {p: dict(c.most_common()) for p, c in sorted(out.items())}


def indels_near(bam, chrom, pos1, radius=30):
    pos0 = pos1 - 1
    out = []
    for a in bam.fetch(chrom, pos0 - radius, pos0 + radius + 1):
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_unmapped:
            continue
        r = a.reference_start
        for op, l in (a.cigartuples or []):
            if op == 1 and abs(r - pos0) <= radius:
                out.append(("I", a.reference_start + r, l))
            if op == 2:
                if abs(r - pos0) <= radius:
                    out.append(("D", a.reference_start + r, l))
                r += l
            elif op in (0, 7, 8, 3):
                r += l
    return Counter(out).most_common()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()
    report = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}",
                  ref=a.ref.upper(), alt=a.alt.upper())
    bt = bam_access.open_tumor()
    report["tumor"] = profile(bt, a.chrom, a.pos, a.ref, a.alt)
    report["tumor_context"] = context_bases(bt, a.chrom, a.pos)
    report["tumor_indels_30bp"] = indels_near(bt, a.chrom, a.pos)
    bn = bam_access.open_normal()
    report["normal"] = profile(bn, a.chrom, a.pos, a.ref, a.alt)
    report["normal_context"] = context_bases(bn, a.chrom, a.pos)
    report["normal_indels_30bp"] = indels_near(bn, a.chrom, a.pos)
    bt.close(); bn.close()
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2, default=list)
    for s in ("tumor", "normal"):
        d = report[s]
        print(f"== {s.upper()} depth={d['depth']} ref={d['n_ref']} alt={d['n_alt']} "
              f"other={d['other_bases']} vaf={d['vaf']}")
        print(f"   alt strands {d['alt_f']}/{d['alt_r_']} SBp={d.get('sb_p')} "
              f"altFragQnames={d['alt_frag_qnames']} altDup={d['alt_dup']} "
              f"altMateCovers={d['alt_mate_covers']}")
        print(f"   altBQ={d['alt_bq']} refBQmed={d['ref_bq_med']}")
        print(f"   altNM={d['alt_nm_sorted']} refNM={d['ref_nm']}")
        print(f"   altExtraMis50={d['alt_extra_mis50']} refExtraMis50={d['ref_extra_mis50']}")
        print(f"   altExtraMisAny={d['alt_extra_mis_any']} refExtraMisAny={d['ref_extra_mis_any']}")
        print(f"   altMisOffsetSets={d['alt_mis_offsets_all']}")
        print(f"   altQposFrac={d['alt_qpos_frac']} refQposFrac={d['ref_qpos_frac']}")
        print(f"   altEndDist={d['alt_end_dist']}")
        print(f"   indel10 alt={d['indel_10_alt']} ref={d['indel_10_ref']}")
        print(f"   qlen alt={d['alt_qlen']} ref={d['ref_qlen']}")
        print(f"   context={report[s + '_context']}")
        print(f"   indels30={report[s + '_indels_30bp']}")


if __name__ == "__main__":
    main()