#!/usr/bin/env python
"""Deep-dive #2 for VAR0017: the C>T at 1-based 21192500 found in both alt reads.

Questions:
 (1) How many T-supporting reads at 21192500 in TUMOR vs NORMAL, and what do they
     carry at 21192501 (the candidate A>G site)?
 (2) Mate of the second alt read overlaps the region -> does it confirm G at 21192501?
 (3) Minor-allele counts across 21192495-21192505 in both samples (context of the
     putative adjacent event), with strand/BQ/MQ of minor-allele reads.
 (4) Per-position reference check: is the local consensus stable (no weak base).
Coordinates: 0-based internal, printed 1-based.
"""
import sys, json
from collections import Counter, defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM = "chr13"
SITE0 = 21192500        # 0-based == 1-based 21192501 (candidate A>G)
ADJ0 = 21192499         # 0-based == 1-based 21192500 (putative C>T)
W0, W1 = SITE0 - 10, SITE0 + 11   # 0-based pileup range

def qpos_of(aln, rp_target):
    for qp, rp in aln.get_aligned_pairs(matches_only=True):
        if rp == rp_target:
            return qp
    return None

def site_pileup(bam):
    out = defaultdict(list)   # pos0 -> list of (base, bq, mq, rev, name)
    for col in bam.pileup(CHROM, W0, W1, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if not (W0 <= p < W1):
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None:
                out[p].append(("-", None, int(aln.mapping_quality), aln.is_reverse, aln.query_name))
                continue
            b = aln.query_sequence[pr.query_position].upper()
            bq = int(aln.query_qualities[pr.query_position]) if aln.query_qualities is not None else None
            out[p].append((b, bq, int(aln.mapping_quality), aln.is_reverse, aln.query_name))
    return out

report = {}
for sample in ("tumor", "normal"):
    bam = bam_access.open_tumor() if sample == "tumor" else bam_access.open_normal()
    pl = site_pileup(bam)
    per_pos = {}
    for p in sorted(pl):
        bases = Counter(b for b, *_ in pl[p])
        minor = {b: n for b, n in bases.items() if n and b != "-"}
        if len(minor) > 1:
            top = max(minor.items(), key=lambda kv: kv[1])
            others = {b: n for b, n in minor.items() if b != top[0]}
            per_pos[str(p + 1)] = dict(total=len(pl[p]), counts=dict(minor),
                                       dominant=top[0])
    # detail: reads with T at ADJ0 (1-based 21192500)
    adj_reads = [r for r in pl[ADJ0] if r[0] == "T"]
    adj_detail = []
    for b, bq, mq, rev, name in adj_reads:
        # find the read object to ask its base at SITE0
        detail = dict(name=name, bq_at_adj=bq, mq=mq, strand="-" if rev else "+",
                      base_at_site=None, bq_at_site=None)
        for aln in bam.fetch(CHROM, SITE0, SITE0 + 1):
            if aln.query_name != name:
                continue
            qp = qpos_of(aln, SITE0)
            if qp is not None:
                detail["base_at_site"] = aln.query_sequence[qp].upper()
                detail["bq_at_site"] = int(aln.query_qualities[qp]) if aln.query_qualities else None
            break
        adj_detail.append(detail)
    # alt reads (G at SITE0): strand, name; then their ADJ0 base and mates
    alt_reads = [r for r in pl[SITE0] if r[0] == "G"]
    alt_detail = []
    for b, bq, mq, rev, name in alt_reads:
        d = dict(name=name, bq=bq, mq=mq, strand="-" if rev else "+")
        for aln in bam.fetch(CHROM, SITE0, SITE0 + 1):
            if aln.query_name != name:
                continue
            d["cigar"] = aln.cigarstring
            d["nm"] = aln.get_tag("NM") if aln.has_tag("NM") else None
            d["mate_start_1based"] = aln.next_reference_start + 1
            d["mate_rev"] = aln.mate_is_reverse
            d["tlen"] = aln.template_length
            # mate record: fetch mate region and match name
            m0, m1 = aln.next_reference_start, aln.next_reference_start + 300
            for mm in bam.fetch(CHROM, m0, min(m1, bam.get_reference_length(CHROM))):
                if mm.query_name == name and (mm.is_reverse != aln.is_reverse):
                    qpm = qpos_of(mm, SITE0)
                    d["mate_covers_site"] = qpm is not None
                    if qpm is not None:
                        d["mate_base_at_site"] = mm.query_sequence[qpm].upper()
                        d["mate_bq_at_site"] = int(mm.query_qualities[qpm]) if mm.query_qualities else None
                        qpa = qpos_of(mm, ADJ0)
                        if qpa is not None:
                            d["mate_base_at_adj"] = mm.query_sequence[qpa].upper()
                    d["mate_mapq"] = int(mm.mapping_quality)
                    d["mate_mq_tag"] = mm.get_tag("MQ") if mm.has_tag("MQ") else None
                    break
            break
        alt_detail.append(d)
    report[sample] = dict(per_pos_minor=per_pos,
                          adj_T_reads=adj_detail,
                          alt_G_reads=alt_detail)
    bam.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0017/deepdive2.json", "w") as f:
    json.dump(report, f, indent=1)
print(json.dumps(report, indent=1))