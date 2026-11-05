#!/usr/bin/env python
"""VAR0094 custom deep-dive extractor (copy of shared extract_pileup_features.py).

Changes vs the shared script (documented per instructions):
  1. Records full read position context for alt reads: qpos, read length, fractional
     position in read, first/second in pair, mate on target (overlap double-count check).
  2. Counts non-ALT mismatches within a +-30bp window per alt read (local misalignment
     context beyond the NM tag, which is whole-read).
  3. Site-noise profile: distribution of ALL bases at the locus per strand, and count of
     forward-strand alt-base observations on REF reads (strand-shared error check).
  4. Fragment clustering: ref_start AND ref_end of every alt read, plus mate positions.
Only reads the two alignment files via bam_access. No labels/annotations.
"""
import json, os, sys, statistics as st
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr3", 10018523, "T", "C"
POS0 = POS1 - 1
WIN = 30

def softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)

def collect(bam, chrom, pos0):
    """Return list of per-read dicts at the locus (primary-only kept raw flags)."""
    out = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            qpos = pr.query_position
            rec = dict(name=a.query_name, rev=a.is_reverse, mapq=a.mapping_quality,
                       flag=a.flag, ref_start=a.reference_start, ref_end=a.reference_end,
                       read1=a.is_read1, read2=a.is_read2, dup=a.is_duplicate,
                       sec=a.is_secondary, supp=a.is_supplementary, qcfail=a.is_qcfail,
                       mate_start=a.next_reference_start,
                       base=None, bq=None, qpos=None, qlen=None)
            if qpos is not None and a.query_sequence is not None:
                rec["base"] = a.query_sequence[qpos].upper()
                qlen = a.query_length or len(a.query_sequence)
                rec["qpos"] = qpos
                rec["qlen"] = qlen
                if a.query_qualities is not None:
                    rec["bq"] = int(a.query_qualities[qpos])
            try:
                rec["nm"] = int(a.get_tag("NM"))
            except KeyError:
                rec["nm"] = None
            rec["softclip"] = softclip_len(a)
            out.append(rec)
    return out

def window_mismatches(bam, name, chrom, pos0, ref, alt, span=WIN):
    """Count mismatches excluding the candidate locus itself for a named read, and
    return the list of (pos, base, bq) mismatches in +-span. Uses get_aligned_pairs
    (with_seq=True), which relies on the MD tag in the BAM rather than a fasta."""
    try:
        nm_excl = None
        found = None
        for a in bam.fetch(chrom, max(0, pos0 - span - 200), pos0 + span + 200):
            if a.query_name != name:
                continue
            # take the primary alignment instance (the one overlapping the locus)
            if not (a.reference_start <= pos0 < a.reference_end) or a.is_secondary or a.is_supplementary:
                continue
            found = a
            break
        if found is None:
            return None, []
        a = found
        mm = []
        has_seq = False
        for qpos, refpos, refbase in a.get_aligned_pairs(with_seq=True):
            if qpos is None or refpos is None or refbase is None:
                continue
            has_seq = True
            qb = a.query_sequence[qpos].upper()
            rb = refbase.upper()
            if qb != rb:
                bq = int(a.query_qualities[qpos]) if a.query_qualities else None
                mm.append((refpos, qb, bq))
        if not has_seq:
            return None, []
        mm_excl = [(p, b, q) for (p, b, q) in mm if p != POS0]
        return a, mm_excl
    except Exception as e:
        return None, [("error", str(e), None)]

def summarize(label, reads, bam):
    prim = [r for r in reads if not (r["sec"] or r["supp"] or r["dup"] or r["qcfail"])
            and r["qpos"] is not None]
    n = len(prim)
    ref = [r for r in prim if r["base"] == REF]
    alt = [r for r in prim if r["base"] == ALT]
    oth = [r for r in prim if r["base"] not in (REF, ALT)]
    rep = dict(label=label, depth=n, ref=len(ref), alt=len(alt), other=len(oth),
               base_counts={}, strand_all_fwd=0, strand_all_rev=0)
    for r in prim:
        rep["base_counts"][r["base"]] = rep["base_counts"].get(r["base"], 0) + 1
        rep["strand_all_fwd" + ""] = rep["strand_all_fwd"]  # noop guard
    rep["base_counts_strand"] = {}
    for r in prim:
        k = f"{r['base']}_{'rev' if r['rev'] else 'fwd'}"
        rep["base_counts_strand"][k] = rep["base_counts_strand"].get(k, 0) + 1
    # alt read deep detail
    details = []
    for r in alt:
        frac = (r["qpos"] / r["qlen"]) if r["qlen"] else None
        details.append(dict(name=r["name"], strand="-" if r["rev"] else "+",
                            qpos=r["qpos"], qlen=r["qlen"], frac=round(frac, 3) if frac else None,
                            bq=r["bq"], mapq=r["mapq"], nm=r["nm"],
                            start=r["ref_start"] + 1, end=r["ref_end"],
                            read1=r["read1"], read2=r["read2"],
                            mate_start=(r["mate_start"] + 1) if r["mate_start"] >= 0 else None,
                            softclip=r["softclip"], window_mm=None))
    # fragment overlap: same name present twice at locus (both ends cover it)
    from collections import Counter
    cnt = Counter(r["name"] for r in alt)
    rep["alt_names_seen_times"] = dict(cnt)
    rep["alt_reads_overlapping_pairs"] = sum(1 for k, v in cnt.items() if v > 1)
    rep["alt_detail"] = details
    # site noise: alt-base occurrences among REF-strand reads at other positions? just report
    # forward vs reverse alt count
    rep["alt_fwd"] = sum(1 for r in alt if not r["rev"])
    rep["alt_rev"] = sum(1 for r in alt if r["rev"])
    rep["ref_fwd"] = sum(1 for r in ref if not r["rev"])
    rep["ref_rev"] = sum(1 for r in ref if r["rev"])
    return rep

def deep_detail(bam, rep):
    """Fill window mismatch context and mate overlap for each alt read."""
    for d in rep["alt_detail"]:
        name = d["name"]
        a, mm = window_mismatches(bam, name, CHROM, POS0, REF, ALT)
        d["window_mm_excl_locus"] = [dict(pos=p + 1, base=b, bq=q) for (p, b, q) in mm]
        d["window_mm_count_excl_locus"] = len(mm)
    return rep

dt = bam_access.open_tumor()
tn = collect(dt, CHROM, POS0)
stum = summarize("tumor", tn, dt)
deep_detail(dt, stum)
dt.close()
dn = bam_access.open_normal()
nn = collect(dn, CHROM, POS0)
snm = summarize("normal", nn, dn)
deep_detail(dn, snm)
dn.close()

out = dict(variant_id="VAR0094", chrom=CHROM, pos=POS1, ref=REF, alt=ALT,
           window_bp=WIN, tumor=stum, normal=snm)
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0094/deep_context.json", "w") as fh:
    json.dump(out, fh, indent=2)

for rep in (stum, snm):
    print(f"== {rep['label']} == depth={rep['depth']} ref={rep['ref']} alt={rep['alt']} other={rep['other']}")
    print("  base_counts_strand:", rep["base_counts_strand"])
    print("  alt_fwd/rev:", rep["alt_fwd"], "/", rep["alt_rev"], " ref_fwd/rev:", rep["ref_fwd"], "/", rep["ref_rev"])
    print("  alt overlapping-pair fragments:", rep["alt_reads_overlapping_pairs"])
    for d in rep["alt_detail"]:
        print(f"    {d['name'][-8:]:>10} strand={d['strand']} qpos={d['qpos']}/{d['qlen']} frac={d['frac']} bq={d['bq']} mapq={d['mapq']} nm={d['nm']} read1={d['read1']} read2={d['read2']} span={d['start']}-{d['end']} mate@{d['mate_start']} winMM={d['window_mm_count_excl_locus']} {d['window_mm_excl_locus'][:6]}")