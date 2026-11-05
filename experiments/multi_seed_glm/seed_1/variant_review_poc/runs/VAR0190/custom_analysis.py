#!/usr/bin/env python
"""Deep-dive v2: per-alt-read mismatch details (query_pos, ref_pos order),
flank base qualities, MD tags, cycle positions."""
import sys, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr8", 126623823
POS0 = POS1 - 1
REF, ALT = "G", "T"
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0190/custom_findings.json"


def aligned_columns(a):
    """Yield (query_pos, ref_pos, obs_base, bq) for aligned/match M columns."""
    if a.query_sequence is None or a.cigartuples is None:
        return
    for qp, rp in a.get_aligned_pairs(matches_only=True):
        if qp is None or rp is None:
            continue
        if qp >= len(a.query_sequence):
            continue
        bq = int(a.query_qualities[qp]) if a.query_qualities else None
        yield qp, rp, a.query_sequence[qp].upper(), bq


def indels(a):
    out = []
    rpos = a.reference_start
    for op, ln in (a.cigartuples or []):
        if op == 1:
            out.append(f"INS:{rpos+1}:+{ln}")
        elif op == 2:
            out.append(f"DEL:{rpos+1}:-{ln}")
        if op in (0, 2, 3, 7, 8):
            rpos += ln
    return out


def md_mismatches(a):
    """Parse MD tag: return list of (ref_pos_1based, obs_base)."""
    if not a.has_tag("MD"):
        return []
    md = a.get_tag("MD")
    out = []
    rpos = a.reference_start
    num = ""
    i = 0
    while i < len(md):
        c = md[i]
        if c.isdigit():
            num += c; i += 1; continue
        if num:
            rpos += int(num); num = ""
        if c.isalpha():
            out.append((rpos + 1, c.upper()))
            rpos += 1; i += 1; continue
        if c == "^":
            j = i + 1; del_ref = ""
            while j < len(md) and md[j].isalpha():
                del_ref += md[j]; j += 1
            out.append((rpos + 1, "DEL" + del_ref))
            rpos += len(del_ref); i = j; continue
        i += 1
    return out


def flank_bqs(rows):
    """Mean BQ of bases immediately flanking the variant base (qp-1, qp+1)."""
    alt_vals, ref_vals = [], []
    for r in rows:
        qp = r["qp"]
        if qp - 1 >= 0 and r["aln"].query_qualities:
            alt_vals.append(int(r["aln"].query_qualities[qp - 1]))
        qlen = r["qlen"]
        if qp + 1 < qlen and r["aln"].query_qualities is not None:
            nseq = len(r["aln"].query_sequence)
            if qp + 1 < nseq:
                alt_vals.append(int(r["aln"].query_qualities[qp + 1]))
    return alt_vals


def summarize(rows, label, res):
    alt = [r for r in rows if r["base"] == ALT]
    ref = [r for r in rows if r["base"] == REF]
    print(f"\n=== {label}: total={len(rows)} ref={len(ref)} alt={len(alt)} ===")
    ref_nm = {}
    for r in ref:
        ref_nm[r["nm"]] = ref_nm.get(r["nm"], 0) + 1
    print(f"ref NM dist: {dict(sorted(ref_nm.items()))}")
    res[label] = dict(n_ref=len(ref), n_alt=len(alt), ref_nm_dist=ref_nm, alt=[])

    # collect per-read mismatch positions across ALT reads
    alt_mm_positions = {}
    for r in alt:
        a = r["aln"]
        qp = r["qp"]
        others = []
        for q2, rp, ob, bq in aligned_columns(a):
            if rp == POS0:
                continue
            # compare to ref base via MD (MD lists only mismatching positions)
            others.append(dict(refpos=rp + 1, qp=q2, base=ob, bq=bq))
        md_mm = md_mismatches(a)
        # MD gives real mismatches (vs reference genome)
        detail = dict(
            name=r["name"], cig=r["cigar"], bq=r["bq"], mapq=r["mapq"], rev=r["rev"],
            qp=qp, qlen=r["qlen"], start=r["ref_start"], nm=r["nm"], proper=r["proper"],
            mate=r["mate_pos"], mate_rev=r["mate_rev"],
            md_mism=[(p, b) for p, b in md_mm if p != POS1],
            md=md_mm,
            indels=indels(a),
        )
        for p, b in md_mm:
            if p != POS1:
                alt_mm_positions[(p, b)] = alt_mm_positions.get((p, b), 0) + 1
        res[label]["alt"].append(detail)
        print(f"  {r['name']}")
        print(f"    cig={r['cigar']} bq={r['bq']} mapq={r['mapq']} rev={int(r['rev'])} "
              f"qp={qp}/{r['qlen']} start={r['ref_start']} nm={r['nm']} proper={r['proper']} "
              f"mate={r['mate_pos']} mateRev={int(r['mate_rev'])} indels={indels(a)}")
        print(f"    MD={a.get_tag('MD') if a.has_tag('MD') else 'NA'}")
        print(f"    MD mismatch (excl candidate): {detail['md_mism']}")
        # flank BQ
        fbq = []
        nseq = len(a.query_sequence)
        for dq in (-1, 1):
            q2 = qp + dq
            if 0 <= q2 < nseq and a.query_qualities:
                fbq.append((q2, a.query_sequence[q2].upper(), int(a.query_qualities[q2])))
        print(f"    flank bases: {fbq}")
    print(f"  shared mismatch positions among alt reads (excl candidate): {alt_mm_positions}")
    res[label]["shared_alt_mm"] = {f"{p}:{b}": c for (p, b), c in alt_mm_positions.items()}

    # ref-read mismatch baseline: MD-based mismatch counts on a sample of ref reads
    ref_mm_total = {}
    ref_nm_counts = []
    for r in ref:
        a = r["aln"]
        m = md_mismatches(a)
        ref_nm_counts.append(len(m))
        for p, b in m:
            ref_mm_total[(p, b)] = ref_mm_total.get((p, b), 0) + 1
    print(f"  ref reads: mean n_MD_mismatch={st.mean(ref_nm_counts):.3f}, "
          f"max={max(ref_nm_counts)}, with>0: {sum(1 for x in ref_nm_counts if x>0)}/{len(ref_nm_counts)}")
    top = sorted(ref_mm_total.items(), key=lambda kv: -kv[1])[:10]
    print(f"  top ref mismatch positions: {top[:10]}")
    res[label]["ref_md_mm_mean"] = st.mean(ref_nm_counts)
    res[label]["top_ref_mm"] = {f"{p}:{b}": c for (p, b), c in top}

    # cycle-position comparison: frac of alt bases in first/last 10 cycles vs ref
    def frac_edge(rs, q):
        # q position from read start in sequencing orientation
        vals = []
        for r in rs:
            qp_seq = r["qp"] if not r["rev"] else r["qlen"] - 1 - r["qp"]
            vals.append(qp_seq)
        return vals
    alt_cycles = frac_edge(alt, 0)
    ref_cycles = frac_edge(ref, 0)
    early_alt = sum(1 for c in alt_cycles if c < 10) / max(1, len(alt_cycles))
    early_ref = sum(1 for c in ref_cycles if c < 10) / max(1, len(ref_cycles))
    late_alt = sum(1 for c in alt_cycles if c > 140) / max(1, len(alt_cycles))
    late_ref = sum(1 for c in ref_cycles if c > 140) / max(1, len(ref_cycles))
    print(f"  sequencing-cycle: alt cycles={sorted(alt_cycles)}")
    print(f"    first10cycles: alt={early_alt:.3f} ref={early_ref:.3f}; last10: alt={late_alt:.3f} ref={late_ref:.3f}")
    res[label]["alt_seq_cycles"] = sorted(alt_cycles)
    res[label]["edge_frac"] = dict(alt_first10=early_alt, ref_first10=early_ref,
                                   alt_last10=late_alt, ref_last10=late_ref)


report = {}
bt = bam_access.open_tumor()
rows_t = collect(bt) if False else None
bt.close()

def collect(bam):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            nm = int(aln.get_tag("NM")) if aln.has_tag("NM") else None
            rows.append(dict(
                base=aln.query_sequence[qp].upper(),
                bq=int(aln.query_qualities[qp]) if aln.query_qualities else None,
                mapq=aln.mapping_quality, rev=bool(aln.is_reverse),
                qp=qp, qlen=aln.query_length, ref_start=int(aln.reference_start),
                nm=nm, name=aln.query_name, cigar=aln.cigarstring,
                mate_pos=int(aln.next_reference_start) if aln.next_reference_start is not None else None,
                mate_rev=bool(aln.mate_is_reverse), proper=bool(aln.is_proper_pair),
                aln=aln,
            ))
    return rows

bt = bam_access.open_tumor()
summarize(collect(bt), "TUMOR", report)
bt.close()
bn = bam_access.open_normal()
summarize(collect(bn), "NORMAL", report)
bn.close()

with open(OUT, "w") as fh:
    json.dump(report, fh, indent=2)
print("\nsaved:", OUT)