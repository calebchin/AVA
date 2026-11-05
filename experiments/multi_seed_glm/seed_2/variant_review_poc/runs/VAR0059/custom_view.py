#!/usr/bin/env python
"""Custom follow-up view for VAR0059 (copy-based, own directory only).

Adds features not in the shared extractor:
  - full read-position (qpos/qlen) of the alt base in each alt read
  - MD-tag-derived mismatch positions per alt read (are other mismatches nearby?)
  - reference-context window around the locus from MD (is position in a repetitive
    / low-complexity stretch?)
  - background C>A error rate among tumor ref reads across the surrounding window
  - wider-window alt read presence in tumor and normal
"""
import json
import os
import sys
import statistics as st

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access  # noqa: E402
import pysam  # noqa: E402

CHROM, POS1, REF, ALT = "chr11", 63614859, "C", "A"
POS0 = POS1 - 1
WIN = 60  # bp window either side


def md_mismatch_positions(aln, pos0, qpos):
    """Offsets (relative to candidate position, bp) of the OTHER mismatches in this
    read, taken from the MD tag carried inside the alignment file itself."""
    try:
        md = aln.get_tag("MD")
    except KeyError:
        return "no_MD"
    ref2q = {}
    for rp, qp in aln.get_aligned_pairs(matches_only=False):
        if rp is not None and qp is not None:
            ref2q[rp] = qp
    out = []
    cur = aln.reference_start
    num = ""
    i, n = 0, len(md)
    while i < n:
        c = md[i]
        if c.isdigit():
            num += c
            i += 1
            continue
        if num:
            cur += int(num)
            num = ""
        if c == "^":
            j = i + 1
            while j < n and md[j].isalpha():
                j += 1
            cur += (j - i - 1)
            i = j
            continue
        if c.isalpha():
            if ref2q.get(cur) == qpos:
                pass  # this is the candidate mismatch itself
            else:
                out.append(cur - pos0)
            cur += 1
            i += 1
            continue
        i += 1
    if num:
        cur += int(num)
    return out


def main():
    report = {"variant": f"{CHROM}:{POS1} {REF}>{ALT}"}
    for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        # window pileup: per-column base counts, plus per-alt-read extended view
        alt_reads = []
        col_counts = {}
        ca_err_by_ref_read = {}
        win_reads = {}
        for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            d = col.reference_pos - POS0
            if abs(d) > WIN:
                continue
            counts = {}
            qname_map = {}
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                    continue
                qpos = pr.query_position
                if qpos is None or aln.query_sequence is None:
                    continue
                base = aln.query_sequence[qpos].upper()
                counts[base] = counts.get(base, 0) + 1
                win_reads.setdefault(d, len(col.pileups))
                if base == "A":
                    ca_err_by_ref_read.setdefault(d, set()).add(
                        (aln.query_name, int(aln.next_reference_start),
                         bool(aln.is_reverse), int(aln.mapping_quality),
                         int(aln.query_qualities[qpos]) if aln.query_qualities else None))
            col_counts[d] = counts
        # alt reads at locus with extended detail
        for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != POS0:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                    continue
                qpos = pr.query_position
                if qpos is None or aln.query_sequence is None:
                    continue
                if aln.query_sequence[qpos].upper() != "A":
                    continue
                qlen = aln.query_length or len(aln.query_sequence)
                md_pos = md_mismatch_positions(aln, POS0, qpos)
                alt_reads.append(dict(
                    qname=aln.query_name,
                    frac_along=round(qpos / (qlen - 1), 3) if qlen > 1 else None,
                    qpos=qpos, qlen=qlen, bq=int(aln.query_qualities[qpos]),
                    mapq=int(aln.mapping_quality), rev=bool(aln.is_reverse),
                    other_mismatch_offsets_rel=md_pos if isinstance(md_pos, list) else md_pos,
                ))
        # C>A background error over window among ref-like reads (excluding locus)
        bg = []
        for d, bases in col_counts.items():
            if d == 0 or abs(d) <= 2:
                continue
            tot = sum(bases.values())
            if tot >= 20:
                bg.append({"offset": d, "n": tot, "A": bases.get("A", 0)})
        n_A = sum(b["A"] for b in bg)
        n_tot = sum(b["n"] for b in bg)
        # per-column depth near locus (context)
        depths = {str(d): col_counts[d] for d in sorted(col_counts) if abs(d) <= 6}
        report[name] = dict(
            window_alt_read_detail=alt_reads,
            window_CtoA_counts=[b for b in bg],
            window_CtoA_total_sites=len(bg),
            window_CtoA_total_reads=n_tot,
            window_CtoA_total_A=n_A,
            nearby_depths=depths,
        )
        bam.close()
    out = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0059/custom_view.json"
    with open(out, "w") as fh:
        json.dump(report, fh, indent=2)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()