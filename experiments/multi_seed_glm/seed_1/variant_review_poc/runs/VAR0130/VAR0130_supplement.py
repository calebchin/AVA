#!/usr/bin/env python
"""Supplement custom features for VAR0130 chr22:33944676 C>A.
Changes vs shared extractor: fetch reads and inspect qnames/mates (fragment
identity), template length, read1/read2, per-read NM of ref reads, mismatch
positions within each read, and mate-level confirmation of the alt.
pysam get_aligned_pairs -> (query_pos, ref_pos).
"""
import json, sys
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr22", 33944676, "C", "A"
POS0 = POS1 - 1


def inspect(bam, label):
    out = {"sample": label, "reads": []}
    for aln in bam.fetch(CHROM, POS0, POS0 + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
            continue
        seq = aln.query_sequence
        if seq is None:
            continue
        qpos = None
        for qp, rp in aln.get_aligned_pairs():
            if rp == POS0:
                qpos = qp
                break
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            nm = None
        mism = []
        # mismatch positions vs REF within this read (query 0-based -> count from read edge)
        for qp, rp, rbase in aln.get_aligned_pairs(with_seq=True):
            if rp is not None and qp is not None and seq[qp].upper() != rbase.upper():
                mism.append(rp + 1)  # 1-based genome pos
        out["reads"].append(dict(
            qname=aln.query_name, flag=aln.flag, base=(seq[qpos].upper() if qpos is not None else None),
            bq=(int(aln.query_qualities[qpos]) if qpos is not None and aln.query_qualities else None),
            is_rev=aln.is_reverse, read1=aln.is_read1, read2=aln.is_read2,
            tlen=aln.template_length, mate_start=int(aln.next_reference_start) + 1,
            mate_rev=aln.mate_is_reverse, ref_start=int(aln.reference_start) + 1,
            ref_end=int(aln.reference_end) if aln.reference_end else None,
            cigar=aln.cigarstring, nm=nm, mapq=aln.mapping_quality,
            dup=aln.is_duplicate, mismatch_genome_pos_1based=sorted(set(mism))))
    return out


res = {}
for openf, label in ((bam_access.open_tumor, "tumor"), (bam_access.open_normal, "normal")):
    bam = openf()
    res[label] = inspect(bam, label)
    bam.close()

for label in ("tumor", "normal"):
    s = res[label]
    alt = [r for r in s["reads"] if r["base"] == ALT]
    ref = [r for r in s["reads"] if r["base"] == REF and r["ref_start"] is not None]
    s["alt_qnames"] = sorted({r["qname"] for r in alt})
    s["alt_n_distinct_qnames"] = len(s["alt_qnames"])
    s["ref_nm_hist"] = dict(Counter(r["nm"] for r in ref if r["nm"] is not None))
    s["alt_read_detail"] = alt
    # do mates of alt reads also carry the variant?
    print(f"== {label}: altn={len(alt)} distinctQ={len(s['alt_qnames'])} refNMhist={s['ref_nm_hist']}")
    for r in alt:
        print(f"  ALT {r['qname']} flag={r['flag']} r1={r['read1']} start={r['ref_start']} end={r['ref_end']} "
              f"tlen={r['tlen']} mate_start={r['mate_start']} mate_rev={r['mate_rev']} bq={r['bq']} nm={r['nm']} "
              f"cigar={r['cigar']} mism={r['mismatch_genome_pos_1based']}")

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0130/supplement.json", "w") as fh:
    json.dump(res, fh, indent=2, default=list)