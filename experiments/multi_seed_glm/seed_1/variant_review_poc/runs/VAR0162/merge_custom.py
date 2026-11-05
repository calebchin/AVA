#!/usr/bin/env python
"""Adds custom derived features to evidence.json for VAR0162 (runs from my dir).
Derived: per-alt-read quality profile/context, local-context inter-read
inconsistency in the poly-T window, mate coverage of the locus, ref BQ<20 tally.
"""
import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS0, REF, ALT, W = "chr8", 83388879 - 1, "C", "T", 12

def locus_rows(bam):
    row = {}
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        if col.reference_pos != POS0: continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail: continue
            qpos = pr.query_position
            base = a.query_sequence[qpos].upper() if qpos is not None else None
            bq = int(a.query_qualities[qpos]) if (qpos is not None and a.query_qualities is not None) else None
            row[(a.query_name, a.is_reverse)] = (a, base, bq, qpos)
    return row

feats = {}
for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    row = locus_rows(bam)
    ref_bqs = [info[2] for info in row.values() if info[1] == REF]
    alt_reads = []
    for (name, is_rev), (a, base, bq, qpos) in row.items():
        if base != ALT: continue
        seq, qual = a.query_sequence, a.query_qualities
        lo, hi = max(0, qpos - W), min(len(seq), qpos + W + 1)
        mean_q = round(sum(int(v) for v in qual) / len(qual), 1)
        # mate coverage of the locus
        mate_base = mate_bq = None
        try:
            for col2 in bam.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter",
                                   max_depth=1_000_000, min_base_quality=0):
                if col2.reference_pos != POS0: continue
                for pr2 in col2.pileups:
                    a2 = pr2.alignment
                    if a2.query_name == name and a2.is_reverse != is_rev and pr2.query_position is not None:
                        mate_base = a2.query_sequence[pr2.query_position].upper()
                        mate_bq = int(a2.query_qualities[pr2.query_position]) if a2.query_qualities is not None else None
        except ValueError:
            pass
        alt_reads.append(dict(qname=name, strand=("-" if is_rev else "+"), qpos=qpos,
                              read_len=len(seq), bq_at_locus=bq, read_mean_bq=mean_q,
                              ctx_seq=seq[lo:hi], ctx_bq=[int(v) for v in qual[lo:hi]],
                              nm=int(a.get_tag("NM")), ref_start=int(a.reference_start),
                              mate_base_at_locus=mate_base, mate_bq_at_locus=mate_bq))
    feats[label] = dict(
        ref_bq_lt20=sum(1 for q in ref_bqs if q < 20), ref_n=len(ref_bqs),
        ref_bq_lt20_frac=round(sum(1 for q in ref_bqs if q < 20) / max(1, len(ref_bqs)), 4),
        alt_reads_detail=alt_reads,
    )
    bam.close()

# inter-read local-context inconsistency among alt reads (error-prone region signal)
ta = feats["tumor"]["alt_reads_detail"]
ctxs = [r["ctx_seq"] for r in ta]
n_unique_ctx = len(set(ctxs))
consensus_ctx = None
if ctxs:
    consensus_ctx = "".join(max({(c[i] if i < len(c) else "-") for c in ctxs}.items(), key=lambda kv: 0 if kv[0]=="-" else kv[1])[1] if False else max((c[i] for c in ctxs if i < len(c)), key=(lambda x, ctxs=ctxs, i=i: sum(1 for c in ctxs if i < len(c) and c[i] == x))) for i in range(min(len(c) for c in ctxs)))
mism_vs_consensus = [sum(1 for i in range(min(len(c) for c in ctxs)) if c[i] != consensus_ctx[i]) for c in ctxs]
feats["tumor"]["alt_local_context_consensus"] = consensus_ctx
feats["tumor"]["alt_ctx_unique_count"] = n_unique_ctx
feats["tumor"]["alt_ctx_mismatches_vs_consensus"] = mism_vs_consensus

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0162/evidence.json") as fh:
    doc = json.load(fh)
doc["custom_features"] = dict(
    note="Derived locally (VAR0162_extractor.py/custom_view.py/merge_custom.py in my run dir): "
         "per-alt-read quality profile, +-12bp context, mate coverage, ref BQ tail, local-context concordance.",
    **feats)
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0162/evidence.json", "w") as fh:
    json.dump(doc, fh, indent=2)
print("merged; alt ctx consensus rows:")
for r in ta:
    print(r["qname"], r["strand"], "bq@locus", r["bq_at_locus"], "meanBQ", r["read_mean_bq"], "ctx", r["ctx_seq"])
print("unique ctx:", n_unique_ctx, "mism vs consensus:", mism_vs_consensus, "mate coverings:", [(r["mate_base_at_locus"], r["mate_bq_at_locus"]) for r in ta])