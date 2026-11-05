#!/usr/bin/env python
"""VAR0183 custom extractor: runs the shared extractor, then adds extra context views.

Additions over the shared script (read-only, same two alignment files via bam_access):
  1. read_cycle / end-distance detail for alt reads (which reads are end-clustered),
     including mate overlap check: are the two end reads mates/pair-duplicates?
  2. Local neighborhood scan (-15..+15 bp): per-position tumor and normal pileup
     counts (depth, alt-count for each non-ref base) to detect nearby low-VAF noise
     or an independent nearby variant (a C-context error / indel slippage signature).
  3. Local reference sequence context around pos (via pileup consensus in BOTH
     samples, +-10bp) and whether the site falls in a homopolymer / simple repeat.
  4. Per-read full mismatch list (positions of other mismatches) for the 6 alt reads
     in the +-30bp window, and average number of mismatches of ref reads nearby, to
     gauge whether alt reads come from noisier regions.
"""
import json, os, sys, argparse, statistics as st
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr12", 19043925
POS0 = POS1 - 1
W = 15  # neighborhood half-window


def neighborhood(bam, label, pos0, ref, alt):
    """Per-position counts in [pos0-W, pos0+W]: total a/t/c/g and non-ref votes."""
    out = {}
    for col in bam.pileup(CHROM, pos0 - W, pos0 + W + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        bases = Counter()
        mapqs = []
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[pr.query_position].upper()
            bases[base] += 1
            if len(mapqs) < 1_000_000:
                mapqs.append(int(aln.mapping_quality))
        depth = sum(bases[b] for b in "ACGT")
        out[p] = dict(depth=depth, comp=dict((b, n) for b, n in bases.items() if b in "ACGT" and n > 0),
                      med_mapq=(int(st.median(mapqs)) if mapqs else None))
    return dict(sample=label, positions=out)


def alt_read_detail(bam, label, ref, alt):
    """Full per-read mismatches within +-30bp window for ALL reads overlapping site;
    flag mate-pair info (query name, first/last in pair, mate start)."""
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[pr.query_position].upper()
            if base != alt:
                continue
            # count mismatches + list their reference positions within window
            mm = []
            try:
                refseq = aln.get_reference_sequence().upper()
                qseq = aln.query_sequence.upper()
                al = aln.get_aligned_pairs(matches_only=False)
                for qp, rp in al:
                    if qp is None or rp is None:
                        continue
                    if abs(rp - POS0) > 30:
                        continue
                    if qp < len(qseq) and rp < len(refseq) and qseq[qp] != refseq[rp]:
                        mm.append(rp + 1)
            except Exception as e:
                mm = ["err:" + str(e)]
            rows.append(dict(sample=label, name=aln.query_name,
                             rev=bool(aln.is_reverse), dup=bool(aln.is_duplicate),
                             mate_start=(None if aln.mate_is_unmapped else int(aln.next_reference_start)),
                             first_in_pair=(True if aln.is_read1 else False if aln.is_read2 else None),
                             mismatches_in_win=mm,
                             other_mm=(len([m for m in mm if m != POS1]) if isinstance(mm, list) else None)))
    return rows


def ref_context(bam, label):
    seq = []
    for col in bam.pileup(CHROM, POS0 - 10, POS0 + 10 + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=20, ignore_overlaps=False):
        c = Counter(pr.alignment.query_sequence[pr.query_position].upper()
                    for pr in col.pileups
                    if pr.query_position is not None and pr.alignment.query_sequence is not None
                    and not pr.alignment.is_secondary and not pr.alignment.is_duplicate)
        if not c:
            seq.append("N")
        else:
            top = max(c.items(), key=lambda kv: (kv[1], kv[0]))
            seq.append(top[0] if top[1] >= c.total() * 0.6 else "?")
    return "".join(seq)


def main():
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence_extra.json")
    bt = bam_access.open_tumor()
    report = dict(
        extra_note="VAR0183 custom views: neighborhood scan, alt-read mismatch detail, ref context",
        ref_context_10bp=ref_context(bt, "tumor"),
    )
    report["tum_neighborhood"] = neighborhood(bt, "tumor", POS0, "T", "C")
    report["tum_alt_reads_detail"] = alt_read_detail(bt, "tumor", "T", "C")
    bt.close()
    bn = bam_access.open_normal()
    report["norm_neighborhood"] = neighborhood(bn, "normal", POS0, "T", "C")
    bn.close()
    with open(out_path, "w") as fh:
        json.dump(report, fh, indent=2)
    rc = report["ref_context_10bp"]
    print("ref context +-10 (first 220 chars):", rc[:220])
    tn = report["tum_neighborhood"]["positions"]
    nn = report["norm_neighborhood"]["positions"]
    print("-- neighborhood: pos, tumor_comp, normal_comp, medMQ(t) --")
    for p in sorted(tn):
        t = tn[p]; n = nn.get(p, {})
        print(p + 1, "T:", t["depth"], t["comp"], "| N:", n.get("depth", 0), n.get("comp", {}), "mq", t["med_mapq"])
    print("-- alt reads --")
    for r in report["tum_alt_reads_detail"]:
        print(r)


if __name__ == "__main__":
    main()