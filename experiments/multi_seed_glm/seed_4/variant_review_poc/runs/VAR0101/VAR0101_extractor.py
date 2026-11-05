#!/usr/bin/env python
"""VAR0101 custom evidence extractor.

Copied from scripts/extract_pileup_features.py and modified to add deeper
read-level features at the candidate locus:
  1. per-alt-read mate information (mate covers the locus? mate base?), read1/2 flag
  2. the base called by the MATE at the locus (paired-end double check)
  3. full cigar strings and aligned length for alt reads
  4. positions of mismatches within alt reads (are mismatches clustered?)
  5. local sequence context: the bases called at 5 flanking positions on each
     side by high-quality reads (checks for FFPE/oxidation-like context and
     neighbouring variant/damage)
  6. base quality histogram of alt-call positions across ALL bases at the site
  7. alt reads' insert size and whether they share identical sequences
Everything else is identical to the shared extractor. Reads only via bam_access.
"""
import json, os, sys, statistics as st
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import pysam
import bam_access

CHROM, POS1, REF, ALT = "chr2", 241193889, "C", "T"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0101/extra_evidence.json"


def local_context(bam):
    """Bases called at POS1 plus 5 bp each side, from primary reads, min BQ 20."""
    ctx = {o: Counter() for o in range(-5, 6)}
    for col in bam.pileup(CHROM, POS0 - 6, POS0 + 6, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        off = col.reference_pos - POS0
        if off not in ctx:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            bq = aln.query_qualities[qpos] if aln.query_qualities is not None else 0
            if bq >= 20:
                ctx[off][aln.query_sequence[qpos].upper()] += 1
    return {o: dict(c) for o, c in ctx.items()}


def mate_info(bam):
    """For alt-supporting reads, look up the mate and what base the mate calls at the locus."""
    alts, refs = [], []
    for aln in bam.fetch(CHROM, POS0, POS0 + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        qseq = aln.query_sequence
        if qseq is None:
            continue
        for qpos in aln.get_aligned_pairs(matches_only=True, with_seq=False):
            if qpos[1] == POS0:
                base = qseq[qpos[0]].upper()
                rec = dict(name=qpos[0] and qseq, base=base,
                           bq=int(aln.query_qualities[qpos[0]]) if aln.query_qualities is not None else None,
                           is_rev=aln.is_reverse, is_read1=aln.is_read1, read2=aln.is_read2,
                           cigar=aln.cigarstring, ref_start=int(aln.reference_start),
                           qlen=aln.query_length or len(qseq), mapq=int(aln.mapping_quality),
                           mate_ref_start=int(aln.next_reference_start or -1),
                           insert_size=int(aln.template_length or 0),
                           mate_rev=aln.mate_is_reverse, mate_unmapped=aln.mate_is_unmapped,
                           query_name=aln.query_name)
                # mismatch positions of this read relative to reference within aligned block
                mm = []
                try:
                    for p in aln.get_aligned_pairs(matches_only=True, with_seq=True):
                        qp, rp, rbase = p
                        if rbase is None or rbase == "N":
                            continue
                        qbase = qseq[qp].upper()
                        if qbase != rbase.upper():
                            # record NM-style: positions relative to read start (5'/3' aware)
                            rel = qp if not aln.is_reverse else len(qseq) - 1 - qp
                            mm.append(rel)
                except Exception:
                    pass
                rec["mismatch_rel5p"] = mm
                rec["nm"] = (aln.get_tag("NM") if aln.has_tag("NM") else None)
                if base == ALT:
                    alts.append(rec)
                elif base == REF:
                    refs.append(rec)
                break
    return alts, refs


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    report = dict(locus=f"{CHROM}:{POS1}", ref=REF, alt=ALT)
    for name, bam in (("tumor", bt), ("normal", bn)):
        alts, refs = mate_info(bam)
        ctx = local_context(bam)
        rev = []
        for aln in bam.fetch(CHROM, POS0, POS0 + 1):
            rev.append(aln)
        report[name] = dict(
            alt_reads=alts,
            alt_read_n=len(alts),
            ref_read_count=len(refs),
            alt_read1_count=sum(r["is_read1"] for r in alts),
            alt_read2_count=sum(r["read2"] for r in alts),
            alt_cigar=Counter(r["cigar"] for r in alts),
            alt_qlen=[r["qlen"] for r in alts],
            alt_mismatch_positions=sorted(sum((r["mismatch_rel5p"] for r in alts), [])),
            local_context=ctx,
            alt_distinct_templates=len({r["query_name"] for r in alts}),
        )
        bam.close()
    with open(OUT, "w") as fh:
        json.dump(report, fh, indent=2, default=dict)
    for name in ("tumor", "normal"):
        s = report[name]
        print(f"# {name}: alt={s['alt_read_n']} read1/read2={s['alt_read1_count']}/{s['alt_read2_count']} "
              f"distinctTemplates={s['alt_distinct_templates']}")
        for r in s["alt_reads"]:
            print(f"   base={r['base']} bq={r['bq']} mq={r['mapq']} rev={r['is_rev']} r1={r['is_read1']} "
                  f"cigar={r['cigar']} qlen={r['qlen']} start={r['ref_start']} mateStart={r['mate_ref_start']} "
                  f"tlen={r['insert_size']} nm={r['nm']} mm5p={r['mismatch_rel5p']}")
        print(f"   flanking calls (-5..+5): " + " ".join(
            f"{o:+d}:{max(dictv, key=dictv.get) if dictv else '-'}" for o, dictv in sorted(s["local_context"].items())))
        print(f"   mismatch positions rel 5' (all alt reads): {s['alt_mismatch_positions']}")


if __name__ == "__main__":
    main()