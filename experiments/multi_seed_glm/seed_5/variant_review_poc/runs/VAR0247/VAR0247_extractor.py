#!/usr/bin/env python
"""VAR0247 custom extractor -- modified copy of the shared script.

Changes vs the shared extract_pileup_features.py:
 1. Also profiles REF reads and OTHER reads at the site (NM, end_dist, BQ, read
    length) to establish the local background for mismatch/edge metrics.
 2. Dumps full per-read detail for ALL reads at the site: CIGAR, read length,
    mate start, whether the mate also overlaps this locus, per-read mismatches.
 3. For alt reads, lists the mismatch positions within the read (relative to
    reference, from the MD tag) to see whether mismatches cluster together
    (local misalignment patch) or are diffuse.
 4. Counts, within +-100bp window, the depth and alt evidence in the NORMAL at
    lower-stringency (min_base_quality=0) to confirm absence of the T allele.
 5. Reports read-length and qpos distribution for alt reads.
"""
import json, os, sys, statistics as st
from scipy.stats import fisher_exact
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr14", 99883204, "G", "T"
POS0 = POS1 - 1


def softclip_len(c):
    if c is None:
        return 0
    return sum(l for op, l in c if op == 4)


def md_mismatch_positions(aln):
    """Mismatched reference offsets (relative to read's ref_start) from MD tag."""
    try:
        md = aln.get_tag("MD")
    except KeyError:
        return None
    mpos, ref_idx, i = [], 0, 0
    num = ""
    md = str(md)
    while i < len(md):
        ch = md[i]
        if ch.isdigit():
            num += ch
        else:
            if num:
                ref_idx += int(num); num = ""
            if ch == "^":
                j = i + 1
                while j < len(md) and not md[j].isdigit():
                    j += 1
                i = j
                continue
            mpos.append(ref_idx)
            ref_idx += 1
        i += 1
    if num:
        ref_idx += int(num)
    return mpos


def profile(bam):
    reads, other_mates = [], []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = bq = end_dist = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    bq = int(aln.query_qualities[qpos])
                qlen = aln.query_length or len(aln.query_sequence)
                end_dist = min(qpos, qlen - 1 - qpos)
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            md = None
            try:
                md = aln.get_tag("MD")
            except KeyError:
                pass
            reads.append(dict(
                base=base, bq=bq, mapq=int(aln.mapping_quality), rev=bool(aln.is_reverse),
                end_dist=end_dist, nm=nm, qlen=aln.query_length, qpos=qpos,
                ref_start=int(aln.reference_start), ref_end=int(aln.reference_end),
                cigar=aln.cigarstring, softclip=softclip_len(aln.cigartuples),
                dup=aln.is_duplicate, sec=aln.is_secondary, supp=aln.is_supplementary,
                qcfail=aln.is_qcfail, proper=aln.is_proper_pair,
                mate_start=(int(aln.next_reference_start) if aln.next_reference_start >= 0 else None),
                md=md, name=aln.query_name))

    prim = [r for r in reads if not (r["sec"] or r["supp"] or r["dup"] or r["qcfail"])
            and r["qpos"] is not None]

    def agg(key, subset):
        vals = [r[key] for r in subset if r[key] is not None]
        if not vals:
            return dict(n=0)
        return dict(n=len(vals), mean=round(float(st.mean(vals)), 2),
                    median=float(st.median(vals)), min=min(vals), max=max(vals))

    ref_r = [r for r in prim if r["base"] == REF]
    alt_r = [r for r in prim if r["base"] == ALT]
    oth_r = [r for r in prim if r["base"] not in (REF, ALT)]

    out = dict(total=len(reads), primary=len(prim), ref=len(ref_r), alt=len(alt_r),
               other=len(oth_r),
               ref_nm=agg("nm", ref_r), alt_nm=agg("nm", alt_r),
               ref_enddist=agg("end_dist", ref_r), alt_enddist=agg("end_dist", alt_r),
               ref_qlen_dist=set())
    out["alt_detail"] = []
    for r in alt_r:
        mdm = md_mismatch_positions_from_md(r["md"]) if r["md"] else None
        out["alt_detail"].append(dict(
            name=r["name"], strand="-" if r["rev"] else "+", bq=r["bq"], mapq=r["mapq"],
            qpos=r["qpos"], end_dist=r["end_dist"], qlen=r["qlen"], nm=r["nm"],
            cigar=r["cigar"], softclip=r["softclip"], ref_start=r["ref_start"],
            ref_end=r["ref_end"], mate_start=r["mate_start"], proper=r["proper"],
            md=r["md"],
            mismatch_offsets=mdm,
            mismatches_near_var=(sorted(x for x in (mdm or []) if abs(x - (POS0 - r["ref_start"])) <= 15)
                                 if mdm is not None else None)))
    out["ref_nm_histogram"] = hist([r["nm"] for r in ref_r if r["nm"] is not None])
    out["ref_enddist_histogram"] = hist([r["end_dist"] for r in ref_r if r["end_dist"] is not None])
    out["ref_bq"] = agg("bq", ref_r)
    out["other_reads"] = [dict(name=r["name"], base=r["base"], bq=r["bq"], mapq=r["mapq"],
                               qpos=r["qpos"], end_dist=r["end_dist"], strand="-" if r["rev"] else "+")
                          for r in oth_r]
    return out


def md_mismatch_positions_from_md(md):
    mpos, ref_idx, i, num = [], 0, 0, ""
    md = str(md)
    while i < len(md):
        ch = md[i]
        if ch.isdigit():
            num += ch
        else:
            if num:
                ref_idx += int(num); num = ""
            if ch == "^":
                i += 1
                while i < len(md) and not md[i].isdigit():
                    i += 1
                continue
            mpos.append(ref_idx)
            ref_idx += 1
        i += 1
    return mpos


def hist(vals):
    h = {}
    for v in vals:
        h[v] = h.get(v, 0) + 1
    return dict(sorted(h.items()))


def mate_overlap_flags(bam, alts):
    """For alt reads, fetch their mates and check the mate's base at the locus."""
    res = []
    for a in alts:
        mate = None
        try:
            got = list(bam.fetch(contig=a["chrom"] if "chrom" in a else CHROM,
                                 start=a["mate_start"], end=a["mate_start"] + 1)) if a.get("mate_start") is not None else []
            for m in got:
                if m.query_name == a["name"] and (m.is_read2 if not a.get("rev_is_read1") else not m.is_read2):
                    mate = m
                    break
        except Exception:
            pass
        if mate is None:
            res.append(dict(name=a["name"], mate_found=False))
            continue
        # find mate's base at locus
        base = None
        for col in [None]:
            pass
        al = mate
        # get qpos at POS0
        pos = POS0
        p = al.reference_start
        qidx = 0
        found = None
        if al.cigartuples and not al.is_unmapped:
            refp = al.reference_start
            qi = 0
            for op, ln in al.cigartuples:
                if op in (0, 7, 8, 2, 3):
                    if op in (0, 7, 8):
                        if refp <= pos < refp + ln:
                            found = qi + (pos - refp)
                        refp += ln
                        qi += ln
                    elif op == 2:
                        refp += ln
                    else:  # N
                        refp += ln
                elif op in (1, 4):
                    qi += ln
            if found is not None and al.query_sequence:
                base = al.query_sequence[found].upper()
        res.append(dict(name=a["name"], mate_found=True,
                        mate_rev=al.is_reverse, mate_unmapped=al.is_unmapped,
                        mate_start=int(al.reference_start),
                        mate_base=base,
                        mate_mapq=int(al.mapping_quality)))
    return res


def window_alt_count(bam, width=30):
    """Per-position alt counts across +-width bp in ONE fetch (CIGAR walk)."""
    lo, hi = POS0 - width, POS0 + width + 1
    counts = {p: {"depth": 0, "alt": 0} for p in range(lo, hi)}
    try:
        alns = list(bam.fetch(CHROM, max(lo - 200, 0), hi))
    except Exception:
        alns = []
    for al in alns:
        if al.is_unmapped or al.is_secondary or al.is_supplementary or al.is_duplicate \
                or al.is_qcfail or al.query_sequence is None:
            continue
        refp = al.reference_start
        qi = 0
        for op, ln in (al.cigartuples or []):
            if op in (0, 7, 8):
                for off in range(ln):
                    p = refp + off
                    if p in counts:
                        counts[p]["depth"] += 1
                        if al.query_sequence[qi + off].upper() == ALT:
                            counts[p]["alt"] += 1
                refp += ln; qi += ln
            elif op == 2:
                refp += ln
            elif op == 3:
                refp += ln
            elif op in (1, 4):
                qi += ln
            else:
                break
    return [(p + 1, counts[p]["depth"], counts[p]["alt"]) for p in range(lo, hi)]


def main():
    bt, bn = bam_access.open_tumor(), bam_access.open_normal()
    out = dict(variant_id="VAR0247_custom", locus=f"{CHROM}:{POS1}", ref=REF, alt=ALT)
    out["tumor"] = profile(bt)
    out["normal"] = profile(bn)
    out["mate_checks_tumor"] = mate_overlap_flags_mates(bt, out["tumor"]["alt_detail"])
    out["tumor_window_alt"] = [w for w in window_alt_count(bt) if w[2] > 0]
    out["tumor_window_edge"] = window_alt_count(bt)[:3] + window_alt_count(bt)[-3:]
    out["normal_window_alt"] = [w for w in window_alt_count(bn) if w[2] > 0]
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0247/custom_evidence.json", "w") as fh:
        json.dump(out, fh, indent=2, default=str)
    print(json.dumps({k: v for k, v in out.items() if k in
                      ("tumor", "normal")}, indent=2, default=str))
    print("WINDOW alt>0 tumor:", out["tumor_window_alt"])
    print("WINDOW alt>0 normal:", out["normal_window_alt"])
    print("MATE CHECKS:", json.dumps(out["mate_checks_tumor"], indent=1, default=str))
    bt.close(); bn.close()


def mate_overlap_flags_mates(bam, alt_details):
    """Resolve each alt read's mate by name via the mate start, then report the
    mate's base at the locus (overlap concordance check)."""
    res = []
    for d in alt_details:
        ms = d["mate_start"]
        entry = dict(name=d["name"], mate_start=ms)
        if ms is None:
            res.append(entry); continue
        try:
            cands = list(bam.fetch(CHROM, max(ms - 1000, 0), ms + 1000))
        except Exception as e:
            for attempt in range(2):
                try:
                    cands = list(bam.fetch(CHROM, max(ms - 1000, 0), ms + 1000))
                    break
                except Exception as e2:
                    cands = []
                    entry["err"] = str(e2)
            else:
                res.append(entry); continue
        mate = None
        for c in cands:
            if c.query_name == d["name"] and c.reference_start == ms:
                mate = c
                break
        entry["mate_found"] = mate is not None
        if mate is None:
            res.append(entry); continue
        entry["mate_unmapped"] = mate.is_unmapped
        entry["mate_mapq"] = None if mate.is_unmapped else int(mate.mapping_quality)
        entry["mate_rev"] = mate.is_reverse
        # base at locus from mate
        base = None
        refp = mate.reference_start
        qi = 0
        found = None
        for op, ln in (mate.cigartuples or []):
            if op in (0, 7, 8):
                if refp <= POS0 < refp + ln:
                    found = qi + (POS0 - refp)
                refp += ln; qi += ln
            elif op == 2:
                refp += ln
            elif op == 3:
                refp += ln
            elif op in (1, 4):
                qi += ln
        if found is not None and mate.query_sequence:
            base = mate.query_sequence[found].upper()
            bq = mate.query_qualities[found] if mate.query_qualities else None
        else:
            bq = None
        entry["mate_base_at_locus"] = base
        entry["mate_bq_at_locus"] = bq
        entry["mate_spans_locus"] = found is not None
        entry["mate_nm"] = mate.get_tag("NM") if mate.has_tag("NM") else None
        res.append(entry)
    return res


if __name__ == "__main__":
    main()