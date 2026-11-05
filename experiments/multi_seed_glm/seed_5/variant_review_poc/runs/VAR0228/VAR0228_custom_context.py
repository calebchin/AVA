#!/usr/bin/env python
"""Custom extra views for VAR0228 chr22:17037973 T>C (added features beyond shared extractor):
 - mismatch context in +/-50bp window (count of non-consensus bases per position, both samples)
 - identity of 'other' bases at candidate position
 - alt-read pairing detail (mate start, insert size, CIGAR)
 - local sequence context (repeat/homopolymer check from read sequences)
Read-only: uses shared bam_access helper. Adds scripts dir to sys.path.
"""
import sys, os, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr22", 17037973, "T", "C"
POS0 = POS1 - 1
WIN = 50

def window_profile(bam, label):
    counts = collections.defaultdict(collections.Counter)
    tot = collections.Counter()
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, truncate=False,
                          stepper="nofilter", max_depth=100000, min_base_quality=0,
                          ignore_overlaps=False):
        p = col.reference_pos
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                counts[p]["del_or_skip"] += 1
                continue
            base = aln.query_sequence[qpos].upper()
            counts[p][base] += 1
            tot[p] += 1
    # consensus per position and mismatch count
    out = {}
    for p in range(POS0 - WIN, POS0 + WIN + 1):
        c = counts[p]
        n = sum(c[b] for b in "ACGT")
        if n == 0:
            continue
        top, k = c.most_common(1)[0][0], c.most_common(1)[0][1]
        noncons = n - k
        out[p + 1] = dict(n=n, cons=top, noncons=noncons, noncons_frac=round(noncons / n, 4),
                          A=c["A"], C=c["C"], G=c["G"], T=c["T"], other=c.get("del_or_skip", 0))
    return out

def candidate_detail(bam, label):
    recs = collections.defaultdict(list)
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                recs["del_or_skip"].append(dict(dup=aln.is_duplicate,
                                                cigar=aln.cigarstring))
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            recs[base].append(dict(mapq=int(aln.mapping_quality), bq=bq,
                                   rev=aln.is_reverse, dup=aln.is_duplicate,
                                   cigar=aln.cigarstring,
                                   start=int(aln.reference_start),
                                   mate=int((aln.next_reference_start or -1) + 1),
                                   ins=aln.query_alignment_length, tlen=aln.template_length))
    return {k: v[:10] for k, v in recs.items()}

def context_seq(bam, label):
    # collect read sequences spanning candidate; build quick local consensus ±10bp
    seqs = collections.defaultdict(collections.Counter)
    for col in bam.pileup(CHROM, POS0 - 10, POS0 + 11, truncate=False, stepper="nofilter",
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            seqs[col.reference_pos][aln.query_sequence[qpos].upper()] += 1
    s = "".join(seqs[p].most_common(1)[0][0] for p in sorted(seqs) if POS0 - 10 <= p <= POS0 + 10)
    return s

tumor = bam_access.open_tumor()
normal = bam_access.open_normal()

result = dict(candidate="chr22:17037973 T>C")
result["tumor_candidate_detail"] = candidate_detail(tumor, "tumor")
result["normal_candidate_detail"] = candidate_detail(normal, "normal")

tw = window_profile(tumor, "tumor")
nw = window_profile(normal, "normal")
# report positions with noticeable non-consensus signal (>=10%) excluding candidate itself
tw_hot = {p: v for p, v in tw.items() if v["noncons_frac"] >= 0.10}
nw_hot = {p: v for p, v in nw.items() if v["noncons_frac"] >= 0.10}
result["tumor_window_hotspots_ge10pct"] = tw_hot
result["normal_window_hotspots_ge10pct"] = nw_hot
result["tumor_window_noncons_max"] = max((v["noncons"] for k, v in tw.items() if k != POS1), default=0)
result["normal_window_noncons_max"] = max((v["noncons"] for k, v in nw.items() if k != POS1), default=0)
result["local_consensus_context_tumor_21bp"] = context_seq(tumor, "tumor")

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0228/custom_context.json", "w") as f:
    json.dump(result, f, indent=1, default=int)

print("normal candidate detail:", json.dumps(result["normal_candidate_detail"], default=int)[:1500])
print("tumor hotspots >=10%:", {p: (v["cons"], v["noncons"], v["noncons_frac"]) for p, v in tw_hot.items()})
print("normal hotspots >=10%:", {p: (v["cons"], v["noncons"], v["noncons_frac"]) for p, v in nw_hot.items()})
print("local context:", result["local_consensus_context_tumor_21bp"])