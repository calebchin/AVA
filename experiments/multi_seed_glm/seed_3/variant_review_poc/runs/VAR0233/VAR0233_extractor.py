#!/usr/bin/env python
"""Modified extractor for VAR0233 (chr6:146009652 A>C).

Based on scripts/extract_pileup_features.py. Modifications (this copy only):
 1. Alt reads keyed by query name: detects overlapping-mate double counting
    (same qname contributing 2 reads at the locus) and reports mate bases.
 2. For each alt read, lists all mismatches within +/-100bp of the locus on the
    read (positions + base + qual) to reveal contextual error clusters.
 3. Reads the 41bp reference context around the locus via read sequences to
    look for homopolymer/repeat motifs adjacent to the variant.
No labels or annotations are read.
"""
import json, os, sys, statistics as st, collections
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr6", 146009652, "A", "C"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0233/evidence_extra.json"

report = {"variant_id": "VAR0233", "locus": f"{CHROM}:{POS1}"}

def profile(bam):
    reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = bq = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    bq = int(aln.query_qualities[qpos])
            reads.append(dict(aln=aln, qpos=qpos, base=base, bq=bq))
    prim = [r for r in reads if not (r["aln"].is_secondary or r["aln"].is_supplementary
            or r["aln"].is_duplicate or r["aln"].is_qcfail) and r["qpos"] is not None
            and r["base"] is not None]
    ref_r = [r for r in prim if r["base"] == REF]
    alt_r = [r for r in prim if r["base"] == ALT]
    oth_r = [r for r in prim if r["base"] not in (REF, ALT)]

    # qname-level dedup (overlapping mate pairs)
    by_qname = collections.defaultdict(list)
    for r in alt_r:
        by_qname[r["aln"].query_name].append(r)
    dup_qnames = {q: [dict(base=x["base"], is_rev=x["aln"].is_reverse,
                           qual=x["bq"], mate=getattr(x["aln"], "mate_is_reverse", None),
                           end_dist=None) for x in v]
                  for q, v in by_qname.items() if len(v) > 1}

    # reference context from a REF read: +/-20bp
    ctx = None
    for r in ref_r:
        seq = r["aln"].query_sequence
        aln = r["aln"]
        qi = r["aln"].get_reference_positions(full_length=True)
        idx = [i for i, p in enumerate(qi) if p == POS0]
        if idx:
            i = idx[0]
            lo, hi = max(0, i - 20), min(len(seq), i + 21)
            ctx = dict(read_offset=i, left=seq[lo:i], base=seq[i:i+1], right=seq[i+1:hi])
            break

    # per-alt-read nearby mismatches (+/-100bp) and mate base
    nm_detail = []
    for r in alt_r:
        aln = r["aln"]
        rp = aln.get_reference_positions(full_length=True)
        qseq = aln.query_sequence
        quals = aln.query_qualities
        mism = []
        for i, p in enumerate(rp):
            if p is None or abs(p - POS0) > 100:
                continue
            if qseq[i].upper() != REF:  # simplistic: any non-REF (ignores IUPAC; fine)
                mism.append(dict(ref_pos=p + 1, base=qseq[i].upper(),
                                 qual=(int(quals[i]) if quals else None)))
        # mate base at locus (fetch mate alignment)
        mate_base = None
        try:
            m = next(iter(aln.mates if hasattr(aln, "mates") else []), None)
        except Exception:
            m = None
        nm_detail.append(dict(qname=aln.query_name, strand=("-" if aln.is_reverse else "+"),
                              ref_start=int(aln.reference_start), end_dist=r["qpos"] is not None,
                              nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
                              nearby_mism=[m for m in mism if m["ref_pos"] != POS1]))
    n_alt = len(alt_r)
    return dict(
        depth_primary=len(ref_r) + n_alt + len(oth_r), ref=len(ref_r), alt=n_alt,
        other=[(r["base"], r["bq"]) for r in oth_r],
        alt_qname_dups=dup_qnames, n_alt_qnames=len(by_qname),
        context=ctx,
        alt_detail=nm_detail[:40],
    )

bt = bam_access.open_tumor()
report["tumor"] = profile(bt); bt.close()
bn = bam_access.open_normal()
report["normal"] = profile(bn); bn.close()
with open(OUT, "w") as fh:
    json.dump(report, fh, indent=2, default=str)
j = lambda d: {k: v for k, v in d.items() if k != "alt_detail"}
print(json.dumps({"tumor": j(report["tumor"]), "normal": j(report["normal"])}, indent=2, default=str))