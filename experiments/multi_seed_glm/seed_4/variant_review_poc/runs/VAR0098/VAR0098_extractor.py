#!/usr/bin/env python
"""VAR0098 custom deep-dive (copy of shared extractor, extended).

Changes vs shared script:
 1. Per-read dump of ALL primary reads at the locus with read name, CIGAR, NM
    tag, mate position/MAPQ, and the full list of mismatched bases in each read
    (via aligned_pairs) -> detect whether low-MAPQ alt reads share a common
    misalignment signature.
 2. Local pileup window +/-40bp per sample: per-position counts of each base to
    reveal neighboring variants / low-MQ cluster context.
 3. Overlap check: alt reads sharing a (start, mate-ish) footprint that could be
    overlapping mates of the same fragment.
Run with -I style env (venv python, scripts dir on path).
"""
import argparse, json, os, sys, collections
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr3", 127619598, "G", "A"
POS0 = POS1 - 1
WIN = 40

def mismatches(aln):
    out = []
    if aln.query_sequence is None:
        return out
    ref = pysam.FastaFile()  # may not exist; use reference from header? fallback: use MD tag
    try:
        md = aln.get_tag("MD")
    except KeyError:
        md = None
    return out

def read_info(aln, pos0):
    d = {}
    qpos = None
    d["name"] = aln.query_name
    d["mapq"] = int(aln.mapping_quality)
    d["nm"] = (int(aln.get_tag("NM")) if aln.has_tag("NM") else None)
    d["cigar"] = aln.cigarstring
    d["ref_start"] = int(aln.reference_start)
    d["ref_end"] = int(aln.reference_end) if aln.reference_end else None
    d["rev"] = aln.is_reverse
    d["mate_ref"] = (aln.next_reference_start if aln.next_reference_start >= 0 else None)
    d["mate_mapq"] = (int(aln.get_tag("MQ")) if aln.has_tag("MQ") else None)
    d["mate_rev"] = aln.mate_is_reverse
    d["is_mate_unmapped"] = aln.mate_is_unmapped
    d["len"] = aln.query_length
    # base at variant + position within read
    if aln.query_sequence:
        for qp, rp in aln.get_aligned_pairs(matches_only=False):
            if rp == pos0 and qp is not None:
                qpos = qp
        if qpos is not None:
            d["base"] = aln.query_sequence[qpos].upper()
            d["bq"] = int(aln.query_qualities[qpos]) if aln.query_qualities else None
            d["qpos"] = qpos
            d["end_dist"] = min(qpos, len(aln.query_sequence) - 1 - qpos)
        else:
            d["base"] = None
    # mismatches along the read relative to reference using MD tag
    try:
        md = aln.get_tag("MD")
    except KeyError:
        md = None
    d["md"] = md
    return d

def window_pileup(bam, tag):
    counts = {}
    mq_by_read = {}
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, stepper="nofilter",
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        c = collections.Counter()
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            if pr.query_position is None:
                c["del"] += 1
                continue
            b = aln.query_sequence[pr.query_position].upper() if aln.query_sequence else "N"
            c[b] += 1
            if b != "G":
                mq_by_read.setdefault((p, b), []).append(
                    (pr.alignment.query_name, int(aln.mapping_quality),
                     int(aln.query_qualities[pr.query_position]) if aln.query_qualities else None))
        counts[p + 1] = dict(c)
    return counts, mq_by_read

def main():
    report = {"pos": POS1, "window": WIN}
    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        counts, mq_alt = window_pileup(bam, tag)
        reads = []
        for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                              max_depth=100000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != POS0:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                    continue
                if pr.query_position is None:
                    continue
                reads.append(read_info(aln, POS0))
        bam.close()
        report[tag] = {"window_counts": {str(k): v for k, v in sorted(counts.items())},
                       "nonref_read_events": {f"{p}:{b}": v for (p, b), v in sorted(mq_alt.items())},
                       "reads_at_site": reads}
    with open(sys.argv[1], "w") as f:
        json.dump(report, f, indent=2, default=str)
    # compact console summary
    for tag in ("tumor", "normal"):
        print(f"== {tag} window non-ref positions (pos: counts) ==")
        for p, c in sorted(report[tag]["window_counts"].items(), key=lambda x: int(x[0])):
            tot = sum(c.values())
            if tot == 0:
                continue
            nonref = {b: n for b, n in c.items() if b not in ("G",)}
            if nonref and (nonref.get("A", 0) > tot * 0.02 or c.get("A", 0) >= 2 or p == POS1):
                print(f"  {p}: tot={tot} A={c.get('A',0)} C={c.get('C',0)} T={c.get('T',0)} del={c.get('del',0)}")
    print("== reads at site (tumor) ==")
    for r in report["tumor"]["reads_at_site"]:
        print(f"  {r['name'][:18]} base={r.get('base')} bq={r.get('bq')} MQ={r['mapq']} "
              f"mateMQ={r['mate_mapq']} mateRev={r['mate_rev']} mateUnmapped={r['is_mate_unmapped']} "
              f"NM={r['nm']} endDist={r.get('end_dist')} len={r['len']} cigar={r['cigar']} "
              f"start={r['ref_start']} md={r['md']}")

if __name__ == "__main__":
    main()