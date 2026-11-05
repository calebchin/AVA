#!/usr/bin/env python
"""Custom deep-dive for VAR0119 chr5:161359373 A>T (read-level, blind).

Based on the shared extractor but adding, in my OWN copy here:
  - MD-tag-derived mismatch maps for every alt read (pos, query base, baseq)
  - comparison of alt-read mismatch profiles vs a matched-depth sample of ref reads
  - read-group / mate info for alt reads (do they come from the same RG or flowcell lane?)
  - a neighbor window: per-position non-ref counts within +/-60bp of the locus in tumor
  - normal alt check with a lower threshold and per-read dump of any non-ref bases
No labels, no annotation files; only the two alignment files via bam_access.
"""
import json, sys, os, collections, statistics as st
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr5", 161359373, "A", "T"
POS0 = POS1 - 1
WIN = 60
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0119/evidence.json"

def md_mismatches(aln):
    """Return list of (ref_pos1, query_base, baseq) mismatches derived from the MD tag."""
    out = []
    try:
        md = aln.get_tag("MD")
    except KeyError:
        return None
    ref_pos = aln.reference_start
    i = 0
    num = ""
    while i < len(md):
        c = md[i]
        if c.isdigit():
            num += c; i += 1; continue
        if num:
            ref_pos += int(num); num = ""
        if c.isalpha():
            # match/next: find query pos for this ref pos via aligned pairs lazily
            out.append(ref_pos + 1)  # 1-based
            ref_pos += 1
            i += 1
        elif c == "^":
            j = i + 1
            while j < len(md) and md[j].isalpha():
                j += 1
            ref_pos += (j - i - 1)
            i = j
        else:
            i += 1
    # resolve query bases via aligned pairs
    pairs = dict()
    for qp, rp in aln.get_aligned_pairs(matches_only=True):
        pairs[rp] = qp
    res = []
    for rp1 in out:
        rp0 = rp1 - 1
        qp = pairs.get(rp0)
        if qp is None:
            continue
        base = aln.query_sequence[qp].upper()
        bq = int(aln.query_qualities[qp]) if aln.query_qualities is not None else None
        res.append(dict(ref_pos=rp1, base=base, bq=bq))
    return res


def window_profile(bam, pos0=POS0, win=WIN):
    """Per-position ref/alt/other counts within win bp each side (primary, non-del)."""
    lo, hi = max(0, pos0 - win), pos0 + 1 + win
    counts = collections.defaultdict(lambda: collections.Counter())
    for col in bam.pileup(CHROM, lo, hi, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        c = counts[col.reference_pos + 1]
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None:
                c["del/skip"] += 1
                continue
            c[aln.query_sequence[qp].upper() if aln.query_sequence else "?"] += 1
    return {p: dict(cnt) for p, cnt in sorted(counts.items())}


def sample_dump(bam):
    reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qp = pr.query_position
            if qp is None:
                continue
            base = aln.query_sequence[qp].upper() if aln.query_sequence else None
            bq = int(aln.query_qualities[qp]) if aln.query_qualities is not None else None
            tag_rg = None
            try:
                tag_rg = aln.get_tag("RG")
            except KeyError:
                pass
            try:
                nmv = int(aln.get_tag("NM"))
            except (KeyError, TypeError):
                nmv = None
            reads.append(dict(read_id=aln.query_name, base=base, bq=bq,
                              mapq=int(aln.mapping_quality), rev=aln.is_reverse,
                              ref_start=int(aln.reference_start), mate_ref=int(aln.next_reference_start),
                              rg=tag_rg, dup=aln.is_duplicate, nm=nmv,
                              sec=aln.is_secondary or aln.is_supplementary,
                              flag_secondary=False))
    return reads


res = {}
for sample in ("tumor", "normal"):
    bam = bam_access.open_tumor() if sample == "tumor" else bam_access.open_normal()
    reads = sample_dump(bam)
    prim = [r for r in reads if not (r["sec"] or r["dup"])]
    ref_r = [r for r in prim if r["base"] == REF]
    alt_r = [r for r in prim if r["base"] == ALT]
    detail = []
    for r in alt_r:
        # refetch alignment object for MD parsing: map read name -> alignment
        pass
    # need alignment objects for MD: refactor quickly with a second pass
    alts = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qp = pr.query_position
            if qp is None or aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if aln.query_sequence and aln.query_sequence[qp].upper() == ALT:
                mm = md_mismatches(aln)
                qlen = aln.query_length or len(aln.query_sequence)
                try:
                    rg = aln.get_tag("RG")
                except KeyError:
                    rg = None
                try:
                    sa = aln.get_tag("SA")
                except KeyError:
                    sa = None
                alts.append(dict(read_id=aln.query_name, rev=bool(aln.is_reverse),
                                 bq=int(aln.query_qualities[qp]), mapq=int(aln.mapping_quality),
                                 qpos=qp, qlen=qlen, end_dist=min(qp, qlen - 1 - qp),
                                 ref_start=int(aln.reference_start),
                                 mate_ref=int(aln.next_reference_start),
                                 mate_rev=aln.mate_is_reverse if aln.is_paired else None,
                                 rg=rg, sa=sa, nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
                                 softclip=sum(l for op, l in (aln.cigartuples or []) if op == 4),
                                 indel_in_cigar=any(op in (1, 2) for op, l in (aln.cigartuples or [])),
                                 mismatches=mm))
    # ref-read mismatch profile for comparison (up to 40 ref reads with NM>=1 plus some NM==0)
    ref_alns = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qp = pr.query_position
            if qp is None or aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if aln.query_sequence and aln.query_sequence[qp].upper() == REF:
                ref_alns.append(aln)
    ref_mm_counts = []
    for aln in ref_alns:
        mm = md_mismatches(aln)
        ref_mm_counts.append(dict(read_id=aln.query_name, nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
                                  n_mm=len(mm) if mm is not None else None,
                                  mismatches=mm))
    res[sample] = dict(depth=len(prim), ref=len(ref_r), alt=len(alt_r),
                       rg_counts=dict(collections.Counter(r["rg"] for r in prim)),
                       alt_reads=alts,
                       ref_nm_hist=dict(collections.Counter(r["nm"] for r in prim if r["base"] == REF)),
                       ref_mismatch_reads_with_nm_ge1=[
                           d for d in ref_mm_counts if (d["nm"] or 0) >= 1][:40],
                       window=window_profile(bam))
    bam.close()

# summarize window: any nearby position with elevated non-ref counts?
for sample in ("tumor", "normal"):
    w = res[sample]["window"]
    summary = []
    for p, cnt in w.items():
        tot = sum(v for k, v in cnt.items() if k not in ("N", "del/skip"))
        nonrefA = cnt.get("A", 0)
        nonref = max(v for k, v in cnt.items() if k not in ("del/skip", "N")) if tot else 0
        # find second-most-common base fraction
        bases = [(k, v) for k, v in cnt.items() if k not in ("del/skip", "N")]
        tot2 = sum(v for k, v in bases)
        bases.sort(key=lambda x: -x[1])
        frac2 = round(bases[1][1] / tot2, 3) if len(bases) > 1 and tot2 else None
        summary.append(dict(pos=p, tot=tot2, top1=bases[0][0] if bases else None,
                            top1f=round(bases[0][1] / tot2, 3) if bases and tot2 else None,
                            frac2=frac2, second=bases[1][0] if len(bases) > 1 else None))
    res[sample]["window_summary"] = summary

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0119/deepdive.json", "w") as fh:
    json.dump(res, fh, indent=2)

# console digest
for sample in ("tumor", "normal"):
    d = res[sample]
    print(f"== {sample}: depth={d['depth']} ref={d['ref']} alt={d['alt']} RG={d['rg_counts']}")
    for a in d["alt_reads"]:
        mms = a["mismatches"]
        mmstr = "; ".join(f"{m['ref_pos']}{m['base']}(BQ{m['bq']})" for m in (mms or []))
        print(f"   ALT {a['read_id']} rev={a['rev']} BQ={a['bq']} MAPQ={a['mapq']} qpos={a['qpos']}/{a['qlen']} "
              f"end_dist={a['end_dist']} start={a['ref_start']} mate_ref={a['mate_ref']} RG={a['rg']} "
              f"NM={a['nm']} softclip={a['softclip']} indel={a['indel_in_cigar']} SA={str(a['sa'])[:60]}")
        print(f"      mismatches: {mmstr}")
    print("   ref NM hist:", d["ref_nm_hist"])
    # window: positions where 2nd-base fraction > 0.02
    hot = [s for s in d["window_summary"] if (s["frac2"] or 0) > 0.02]
    print(f"   window hotspots (2nd-base frac>2%): {len(hot)}")
    for s in hot[:20]:
        print("   ", s)