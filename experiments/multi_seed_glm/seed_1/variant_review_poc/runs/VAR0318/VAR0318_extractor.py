#!/usr/bin/env python
"""VAR0318 custom extractor (modified copy of the shared script, kept in my own run dir).

Changes vs the shared script:
  * no --out default report duplication; instead, dump the FULL per-read table at the
    locus for BOTH samples (not just alt reads), and for the alt read(s) additionally:
      - full per-base quality string (min/mean/median/fraction of bases BQ<20)
      - query position and distance to BOTH read ends (5' and 3')
      - mate/reference-end info: whether the read's mate also covers the locus
      - read length, alignment start/end, CIGAR string
      - number of read bases with BQ<20 and the read's own average BQ
  * also report, for the tumor, how many reads across the pileup carry a non-ref allele
    INCLUDING duplicates (raw view), and the BQ distribution at the alt position for
    neighboring low-quality context (BQ histogram of all reads at the site).
No label/annotation access; reads come only from bam_access.open_tumor()/open_normal().
"""
import json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr14", 83401569, "G", "T"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0318/custom_probe.json"


def softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def cigar_str(aln):
    if aln.cigartuples is None:
        return None
    return "".join(f"{l}{'MIDNSHP=X'[op]}" for op, l in aln.cigartuples)


def probe(bam, tag):
    reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            rec = dict(
                sample=tag,
                qname=aln.query_name,
                base=(aln.query_sequence[qpos].upper() if (qpos is not None and aln.query_sequence is not None) else None),
                bq=(int(aln.query_qualities[qpos]) if (qpos is not None and aln.query_qualities is not None) else None),
                mapq=int(aln.mapping_quality), is_reverse=bool(aln.is_reverse),
                is_dup=bool(aln.is_duplicate), is_secondary=bool(aln.is_secondary),
                is_supp=bool(aln.is_supplementary), is_qcfail=bool(aln.is_qcfail),
                ref_start=int(aln.reference_start), ref_end=int(aln.reference_end),
                cigar=cigar_str(aln), read_len=aln.query_length,
            )
            if qpos is not None and aln.query_sequence is not None:
                rec["dist_5p"] = qpos
                rec["dist_3p"] = aln.query_length - 1 - qpos
            if aln.query_qualities is not None:
                qs = list(aln.query_qualities)
                rec["read_bq_min"] = min(qs)
                rec["read_bq_mean"] = round(st.mean(qs), 1)
                rec["read_bq_frac_lt20"] = round(sum(1 for q in qs if q < 20) / len(qs), 3)
            else:
                rec["read_bq_min"] = rec["read_bq_mean"] = rec["read_bq_frac_lt20"] = None
            try:
                rec["nm"] = int(aln.get_tag("NM"))
            except KeyError:
                rec["nm"] = None
            # does the mate also cover the locus?
            mate_covered = False
            try:
                mpn, mp = aln.next_reference_name(aln), aln.next_reference_start
                if mpn == CHROM and mp <= POS0 < mp + aln.query_length:
                    mate_covered = True
            except Exception:
                pass
            rec["mate_likely_overlaps_locus"] = mate_covered
            reads.append(rec)
    return reads


tumor = probe(bam_access.open_tumor(), "tumor")
normal = probe(bam_access.open_normal(), "normal")
out = dict(locus=f"{CHROM}:{POS1}", ref=REF, alt=ALT)
for tag, rs in (("tumor", tumor), ("normal", normal)):
    alt_reads = [r for r in rs if r["base"] == ALT]
    ref_bqs = [r["bq"] for r in rs if r["base"] == REF and r["bq"] is not None]
    bq_hist = {}
    for r in rs:
        if r["bq"] is not None:
            key = "<20" if r["bq"] < 20 else ("20-29" if r["bq"] < 30 else ">=30")
            bq_hist.setdefault(key, []).append(r["bq"])
    out[tag] = dict(
        n_reads=len(rs),
        alt_count_all_flags=len(alt_reads),
        alt_count_excl_dup_sec_supp=[r for r in alt_reads if not (r["is_dup"] or r["is_secondary"] or r["is_supp"])] and len([r for r in alt_reads if not (r["is_dup"] or r["is_secondary"] or r["is_supp"])]) or 0,
        ref_bq_hist=dict((k, len(v)) for k, v in bq_hist.items()),
        ref_bq_lt20_n=sum(1 for b in ref_bqs if b < 20),
        alt_read_details=alt_reads,
        distinct_alt_qnames=len({r["qname"] for r in alt_reads}),
    )
with open(OUT, "w") as fh:
    json.dump(out, fh, indent=2)

for tag in ("tumor", "normal"):
    d = out[tag]
    print(f"{tag}: reads={d['n_reads']} alt_all_flags={d['alt_count_all_flags']} alt_nondup={d['alt_count_excl_dup_sec_supp']} distinct_alt_qnames={d['distinct_alt_qnames']} ref_bq_lt20={d['ref_bq_lt20_n']} ref_bq_hist={d['ref_bq_hist']}")
    for r in d["alt_read_details"]:
        print(f"  ALT read {r['qname']} BQ={r['bq']} MQ={r['mapq']} strand={'-' if r['is_reverse'] else '+'} dup={r['is_dup']} "
              f"dist5p={r.get('dist_5p')} dist3p={r.get('dist_3p')} read_len={r['read_len']} NM={r['nm']} "
              f"read_bq_min={r['read_bq_min']} read_bq_mean={r['read_bq_mean']} frac_lt20={r['read_bq_frac_lt20']} "
              f"cigar={r['cigar']} start={r['ref_start']} mate_overlap={r['mate_likely_overlaps_locus']}")
print(f"full record: {OUT}")