#!/usr/bin/env python
"""VAR0195 derived context features: neighbor mismatch landscape, local sequence
context, alt-read mismatch placement, fragment pairing. Uses only bam_access."""
import json, sys, os, statistics as st
from collections import Counter, defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr2", 8550639, "G", "A"
POS0 = POS1 - 1
FLANK = 60  # window +-60 bp


def window_pileup(bam):
    """Per-position base counts (MQ>=1, primary non-dup) over the flank window."""
    counts = defaultdict(Counter)
    for col in bam.pileup(CHROM, POS0 - FLANK, POS0 + FLANK + 1, truncate=False,
                          stepper="nofilter", max_depth=100000, min_base_quality=0,
                          ignore_overlaps=False):
        p = col.reference_pos
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or a.query_sequence is None:
                counts[p]["delskip"] += 1
                continue
            counts[p][a.query_sequence[qp].upper()] += 1
    return counts


def local_consensus(counts):
    seq = {}
    for p in range(POS0 - 30, POS0 + 31):
        c = counts.get(p, Counter())
        tot = sum(v for k, v in c.items() if k != "delskip")
        if tot >= 5:
            seq[p] = c.most_common(1)[0][0]
    order = sorted(seq)
    return "".join(seq[p] for p in order), {p: seq[p] for p in order}


def mismatch_map(bam):
    """For each primary read overlapping the position, record all observed mismatches
    vs the local consensus (ignoring the variant site itself)."""
    cons_counts = window_pileup(bam)
    consensus_map = {}
    for p in range(POS0 - FLANK, POS0 + FLANK + 1):
        c = cons_counts.get(p, Counter())
        tot = sum(v for k, v in c.items() if k != "delskip")
        if tot >= 5:
            consensus_map[p] = c.most_common(1)[0][0]
    out = []
    for a in bam.fetch(CHROM, POS0 - FLANK, POS0 + FLANK + 1):
        if a.is_secondary or a.is_supplementary or a.is_duplicate:
            continue
        if a.query_sequence is None:
            continue
        qidx = 0
        mism = []
        softclip = 0
        for op, ln in (a.cigartuples or []):
            if op == 4:
                softclip += ln
                continue
            if op in (0, 7, 8):  # M/=/X consume both
                for i in range(ln):
                    rp = a.reference_start + qidx
                    if rp in consensus_map:
                        b = a.query_sequence[qidx].upper()
                        if b != consensus_map[rp] and b != "N":
                            bq = a.query_qualities[qidx] if a.query_qualities else None
                            mism.append((rp - POS0, b, consensus_map[rp], bq))
                    qidx += 1
            elif op == 1:
                qidx += ln
                mism.append((qidx, "INS", None, None))
            elif op in (2, 3):
                mism.append((None, "DEL/SKIP", ln, None))
            else:
                qidx += ln
        out.append(dict(
            name=a.query_name, start=int(a.reference_start), rev=bool(a.is_reverse),
            base_at_site=(next((a.query_sequence[i].upper() for i, rp in
                                enumerate(a.get_reference_positions(full_length=False) or [])
                                if rp == POS0), None)),
            mapq=int(a.mapping_quality), rm=True if a.is_read1 else (False if a.is_read2 else None),
            other_mismatches=[m for m in mism if m[0] != 0],
            softclip=softclip, dup=bool(a.is_duplicate), qcfail=bool(a.is_qcfail)))
    return consensus_map, out


def ref_read_nm(bam):
    nms = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or a.query_sequence is None:
                continue
            if a.query_sequence[qp].upper() == REF:
                try:
                    nms.append(int(a.get_tag("NM")))
                except KeyError:
                    pass
    return nms


report = {}
for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    cm, mm = mismatch_map(bam)
    window_pos0 = min(cm) if cm else POS0
    cs, cseq_map = local_consensus(window_pileup(bam))
    nms = ref_read_nm(bam)
    # alt reads detail
    alt_reads = [r for r in mm if r["base_at_site"] == ALT]
    ref_reads = [r for r in mm if r["base_at_site"] == REF]
    # reads with OTHER mismatches besides the variant site
    alt_other_mm = sum(1 for r in alt_reads if r["other_mismatches"])
    ref_other_mm = sum(1 for r in ref_reads if r["other_mismatches"])
    report[tag] = dict(
        consensus_61bp_centered=cs,
        consensus_offset_start_pos1=POS0 - 30 + 1,
        base_at_pos_consensus=cseq_map.get(POS0),
        context_minus10_to_plus5="".join(
            cseq_map.get(p, "?") for p in range(POS0 - 10, POS0 + 6)),
        ref_read_NM=Counter(nms),
        ref_read_NM_median=(st.median(nms) if nms else None),
        n_alt_reads=len(alt_reads), n_ref_reads=len(ref_reads),
        alt_reads_with_other_mismatches=alt_other_mm,
        ref_reads_with_other_mismatches=ref_other_mm,
        alt_read_mismatch_detail=[r for r in alt_reads],
        ref_reads_with_other_mm_detail=[dict(start=r["start"], rev=r["rev"],
                                             other=r["other_mismatches"])
                                        for r in ref_reads if r["other_mismatches"]][:20],
    )
    bam.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0195/derived_context.json", "w") as fh:
    json.dump(report, fh, indent=2, default=lambda o: list(o) if isinstance(o, Counter) else o)

# human-readable summary
for tag in ("tumor", "normal"):
    r = report[tag]
    print(f"== {tag} ==")
    print("  consensus base at site:", r["base_at_pos_consensus"])
    print("  context (-10..+5):", r["context_minus10_to_plus5"])
    print("  ref-read NM dist:", dict(r["ref_read_NM"]))
    print(f"  alt reads={r['n_alt_reads']} with_other_mismatches={r['alt_reads_with_other_mismatches']}")
    for ar in r["alt_read_mismatch_detail"]:
        print(f"    alt read start={ar['start']} rev={ar['rev']} mapq={ar['mapq']} "
              f"mate={ar['rm']} other_mm={len(ar['other_mismatches'])} nmm={ar['other_mismatches']}")
    print(f"  ref reads={r['n_ref_reads']} with_other_mismatches={r['ref_reads_with_other_mismatches']}")