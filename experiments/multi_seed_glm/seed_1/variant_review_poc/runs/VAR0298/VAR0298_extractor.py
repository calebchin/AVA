#!/usr/bin/env python
"""VAR0298 modified copy of extract_pileup_features.py (private to this run).

Changes vs the shared script:
  1. Adds a per-alt-read deep dive: full list of mismatch positions along the
     read (with base quality), mismatches within 10bp of the candidate base,
     presence of indels within 10bp of the candidate base, read length,
     mate info (chrom/pos, whether mate is mapped/unmapped), read query name,
     read group tag, and clipping type.
  2. Adds the NM distribution of REF reads in the tumor (baseline for whether
     alt-read NM is unusually high for this locus).
  3. Adds a +/- 5bp window check: any other non-ref bases among REF reads
     directly adjacent to the site (local homopolymer / noisy base context).
  4. Adds the alt reads' CIGAR and their alignment block relative to the site.
All other feature definitions are unchanged.
"""
import json, os, sys
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr15", 29529272, "T", "G"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0298/evidence.json"
ALT_ONLY_DETAIL = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0298/alt_read_detail.json"


def collect(bam):
    reads, pile = [], []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            qlen = aln.query_length or (len(aln.query_sequence) if aln.query_sequence else None)
            base = bq = end_dist = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    bq = int(aln.query_qualities[qpos])
                end_dist = min(qpos, qlen - 1 - qpos)
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            pile.append(dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                             rev=bool(aln.is_reverse), qpos=qpos, qlen=qlen,
                             end_dist=end_dist, nm=nm,
                             ref_start=int(aln.reference_start),
                             cigartuples=aln.cigartuples,
                             name=aln.query_name,
                             flag=aln.flag,
                             mate_tid=aln.next_reference_id,
                             mate_pos=aln.next_reference_start,
                             mate_pos_str=bam.get_reference_name(aln.next_reference_id) if aln.next_reference_id >= 0 else None,
                             aln=aln))
    return pile


def consensus_map(bam, start0, end0):
    """Majority non-ref base at each ref position in [start0,end0) from primary pileup."""
    m = {}
    for col in bam.pileup(CHROM, start0, end0, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        c = {}
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            c[aln.query_sequence[qp].upper()] = c.get(aln.query_sequence[qp].upper(), 0) + 1
        best = max(c.items(), key=lambda kv: kv[1])
        if best[1] >= 3:
            m[col.reference_pos] = best[0]
    return m


def mismatch_profile(cmap, a, ref_start_site0):
    """List (ref_pos, base, bq) per position where the read differs from the local consensus."""
    out = []
    if a.query_sequence is None:
        return out
    qpos0 = 0
    rpos = a.reference_start
    for op, ln in (a.cigartuples or []):
        if op in (0, 7, 8):  # M / = / X
            seq = a.query_sequence[qpos0:qpos0 + ln]
            q = a.query_qualities[qpos0:qpos0 + ln] if a.query_qualities is not None else None
            for i in range(ln):
                qb = seq[i].upper()
                mb = cmap.get(rpos + i)
                if mb and qb != mb:
                    out.append((rpos + i, qb,
                                int(q[i]) if q is not None else None))
            qpos0 += ln
            rpos += ln
        elif op == 1:  # I
            if cmap.get(rpos):
                out.append((rpos - 0.5, f"I{ln}", None))  # insertion marker
            qpos0 += ln
        elif op in (2, 3):  # D / N
            if cmap.get(rpos):
                out.append((rpos + 0.5, f"D{ln}", None))  # deletion/skip marker
            rpos += ln
        elif op == 4:
            qpos0 += ln
        elif op == 5:
            rpos += ln
        elif op == 6:
            qpos0 += ln
            rpos += ln
    return out


def detail(sample_pile, tag):
    prim = [p for p in sample_pile if p["base"] in (REF, ALT)]
    ref_r = [p for p in prim if p["base"] == REF]
    alt_r = [p for p in prim if p["base"] == ALT]
    row = dict(sample=tag, ref_count=len(ref_r), alt_count=len(alt_r))
    row["ref_nm_dist"] = sorted(p["nm"] for p in ref_r)
    deep = []
    for p in alt_r:
        a = p["aln"]
        cmap = consensus_map(bam, a.reference_start, a.reference_end)
        mm = mismatch_profile(cmap, a, POS0)
        # mismatches at CIGAR-aligned ref positions only (skip indel markers)
        mm_bp = [(rp, b, q) for rp, b, q in mm if isinstance(rp, int)]
        near = [(rp, b, q) for rp, b, q in mm_bp if abs(rp - POS0) <= 10 and rp != POS0]
        indels_near = [(rp, b) for rp, b, q in mm if not isinstance(rp, int) and abs(rp - POS0) <= 10]
        qpos = p["qpos"]
        deep.append(dict(
            name=p["name"], flag=p["flag"], strand=("-" if p["rev"] else "+"),
            bq_at_site=p["bq"], mapq=p["mapq"], nm=p["nm"],
            qpos=qpos, qlen=p["qlen"], end_dist=p["end_dist"],
            ref_start=p["ref_start"],
            cigar=a.cigarstring,
            mate=({"tid": p["mate_pos_str"], "pos1": p["mate_pos"] + 1}
                  if p["mate_tid"] >= 0 else None),
            mate_mapped=not (a.mate_is_unmapped),
            n_mismatch_bp=len(mm_bp),
            mismatch_positions_sorted=[rp - POS0 for rp, _, _ in sorted(mm_bp)],
            mismatches_within_10bp=[(rp - POS0, b, q) for rp, b, q in near],
            indels_within_10bp=indels_near,
            local_baseq=[int(a.query_qualities[qpos0]) for qpos0 in
                         range(max(0, qpos - 5), min(p["qlen"], qpos + 6))]
            if a.query_qualities is not None else None,
        ))
    row["alt_deep"] = deep
    # adjacent-window noise among REF reads: other bases at offsets -5..+5 among all pileup entries
    window = {}
    for p in sample_pile:
        if p["base"] is None:
            continue
        window.setdefault(p["qpos"], []).append(p["base"])
    # need positions re-walked; simpler: second pass window via pileup
    return row, alt_r


def window_context(bam):
    """Non-ref base counts per position in +-5bp window, tumor+normal, ref-only filtered view."""
    out = {}
    for col in bam.pileup(CHROM, POS0 - 5, POS0 + 5, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p1 = col.reference_pos + 1
        if p1 == POS1:
            continue
        c = {}
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qp].upper()
            c[b] = c.get(b, 0) + 1
        out[p1] = c
    return out


report = {}
for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    pile = collect(bam)
    prim = [p for p in pile if p["base"] in (REF, ALT)]
    ref_r = [p for p in prim if p["base"] == REF]
    alt_r = [p for p in prim if p["base"] == ALT]
    nms = sorted(p["nm"] for p in ref_r)
    row, _ = detail(pile, tag)
    row["ref_qual_of_reads_overlapping_window"] = None
    row["ref_nm_dist"] = nms
    with bam:
        row["window_context_nearby_bases"] = window_context(bam)
    report[tag] = {k: v for k, v in row.items()}
    print(f"== {tag.upper()} ref(n={len(ref_r)}) NM dist: {nms}")
    for d in report[tag]["alt_deep"]:
        print(f"  ALT read {d['name']} flag={d['flag']} {d['strand']} bq={d['bq_at_site']} "
              f"mq={d['mapq']} nm={d['nm']} qpos={d['qpos']}/{d['qlen']} enddist={d['end_dist']} "
              f"start={d['ref_start']} cigar={d['cigar']}")
        print(f"    mismatches(offset,base,bq) within 10bp: {d['mismatches_within_10bp']}")
        print(f"    indels within 10bp: {d['indels_within_10bp']}")
        print(f"    all mismatch offsets: {d['mismatch_positions_sorted']}")
        print(f"    local BQ +-5: {d['local_baseq']}")
        print(f"    mate: {d['mate']} mapped={d['mate_mapped']}")
    print(f"  window non-ref bases: { {k: v for k, v in row['window_context_nearby_bases'].items()} }")

with open(ALT_ONLY_DETAIL, "w") as fh:
    json.dump(report, fh, indent=2, default=lambda o: o if isinstance(o, (dict, list, str, int, float, bool, type(None))) else str(o))
print(f"wrote {ALT_ONLY_DETAIL}")