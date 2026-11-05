#!/usr/bin/env python
"""Custom extended read-level probe for VAR0138 (chr14:22253328 C>A).

Adds features the shared extractor does not compute:
  1. Local-context pseudoreference: per-position consensus built from the
     sample's own primary (non-dup/secondary/supp/qcfail) reads in a +/-20bp
     window, used to count per-read "local mismatches" EXCLUDING the variant
     base -- a misaligned-patch / clustered-error detector.
  2. Indel burden (insertion/deletion CIGAR events) overlapping the window.
  3. Simple sequence context (homopolymer / dinucleotide repeat check) around
     the site from the consensus.
  4. Alt-read vs ref-read comparison of local mismatch positions (clustering
     at one flank would suggest a misaligned segment, not a true SNV).
Only reads the two alignment files via bam_access. No labels, no annotations.
"""
import json, os, sys, statistics as st
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr14", 22253328, "C", "A"
POS0 = POS1 - 1
FLANK = 20

def bad(aln):
    return aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail

def probe(bam):
    # --- 1. column consensus over window -----------------------------------
    cols = {}   # pos0 -> list of (base, bq, read_id, is_rev, cigar_ops_at_read)
    indel_events = Counter()  # pos0 -> count of indel CIGAR events at that ref pos
    read_meta = {}            # read_name -> dict(qseq, quals, pairs list of (refpos,qpos,is_del,is_ins))
    for col in bam.pileup(CHROM, POS0 - FLANK, POS0 + FLANK + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0,
                          ignore_overlaps=True):
        p = col.reference_pos
        for pr in col.pileups:
            aln = pr.alignment
            if bad(aln):
                continue
            qpos = pr.query_position
            rm = read_meta.setdefault(aln.query_name, dict(
                qseq=aln.query_sequence, quals=aln.query_qualities,
                is_rev=aln.is_reverse, mapq=aln.mapping_quality, pairs=[]))
            rm["pairs"].append((p, qpos, pr.is_del, pr.is_refskip))
            if qpos is not None and aln.query_sequence is not None:
                cols.setdefault(p, []).append((aln.query_sequence[qpos].upper(),
                                               int(aln.query_qualities[qpos]) if aln.query_qualities is not None else 0,
                                               aln.query_name))
    # indel events: scan reads overlapping window via fetch for cigar detail
    for aln in bam.fetch(CHROM, POS0 - FLANK, POS0 + FLANK + 1):
        if bad(aln) or aln.cigartuples is None:
            continue
        rpos = aln.reference_start
        for op, l in aln.cigartuples:
            if op in (1, 2):
                indel_events[rpos] += 1
                rpos += (0 if op == 1 else l)
            elif op in (0, 7, 8, 3):
                rpos += l

    consensus = {}
    depth_local = {}
    for p, obs in sorted(cols.items()):
        cnt = Counter(b for b, _, _ in obs)
        consensus[p] = cnt.most_common(1)[0][0]
        depth_local[p] = len(obs)

    # --- 2. per-read local mismatches (excluding variant position) ---------
    def local_mm(read_name_rows, exclude_pos):
        # group this read's (refpos,qpos) data
        by_r = {}
        name = None
        for p, qpos, is_del, is_skip in read_name_rows:
            pass
        return read_name_rows
    # Rebuild per-read maps directly
    per_read = {}
    for p, obs in cols.items():
        for base, bq, name in obs:
            per_read.setdefault(name, {})[p] = (base, bq)
    local = {}
    for name, obs in per_read.items():
        mism = []
        for p in range(POS0 - 15, POS0 + 16):
            if p == POS0 or p not in obs:
                continue
            if obs[p][0] != consensus.get(p):
                mism.append((p - POS0, obs[p][0], consensus.get(p)))
        local[name] = dict(
            n_mismatch=len(mism),
            mismatch_offsets=[m[0] for m in mism],
            has_variant=(obs.get(POS0, (None,))[0] == ALT))
    alt_l = [v for v in local.values() if v["has_variant"]]
    ref_l = [v for v in local.values() if not v["has_variant"]]

    def agg(vals):
        if not vals:
            return dict(n=0, mean=None, median=None, min=None, max=None)
        return dict(n=len(vals), mean=round(st.mean(vals), 2),
                    median=st.median(vals), min=min(vals), max=max(vals))

    seq_ctx = "".join(consensus.get(p, "?") for p in range(POS0 - 10, POS0 + 11))
    out = dict(
        local_depth=depth_local,
        alt_n=len(alt_l), ref_n=len(ref_l),
        alt_local_mismatch_excl_variant=agg([v["n_mismatch"] for v in alt_l]),
        ref_local_mismatch=agg([v["n_mismatch"] for v in ref_l]),
        alt_reads_with_3p_or_5p_clustered_mm=sum(
            1 for v in alt_l if v["n_mismatch"] >= 3 and
            (all(o <= -10 for o in v["mismatch_offsets"]) or all(o >= 10 for o in v["mismatch_offsets"]))),
        indel_events_in_window_20bp=dict(indel_events),
        indel_events_total_in_window=sum(indel_events.values()),
        ref_consensus_minus10_plus10=seq_ctx,
        variant_consensus=consensus.get(POS0),
        alt_reads_detail=sorted(
            [dict(name=n, mm=v["n_mismatch"], offsets=v["mismatch_offsets"])
             for n, v in local.items() if v["has_variant"]],
            key=lambda d: d["mm"], reverse=True),
    )
    return out

bt = bam_access.open_tumor()
tum = probe(bt); bt.close()
bn = bam_access.open_normal()
nor = probe(bn); bn.close()

base = json.load(open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0138/evidence.json"))
base["custom_probe"] = dict(
    method=("per-position consensus from sample's own primary reads +/-20bp; "
            "per-read mismatches vs consensus counted in +/-15bp excluding variant base; "
            "indel CIGAR events counted in +/-20bp"),
    tumor=tum, normal=nor)
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0138/evidence.json", "w") as fh:
    json.dump(base, fh, indent=2)

for tag, s in (("TUMOR", tum), ("NORMAL", nor)):
    print(f"{tag}: alt_n={s['alt_n']} ref_n={s['ref_n']} indels_window={s['indel_events_total_in_window']} "
          f"altLocalMM={s['alt_local_mismatch_excl_variant']} refLocalMM={s['ref_local_mismatch']} "
          f"ctx={s['ref_consensus_minus10_plus10']}")
print("TUMOR alt-read local mismatch offsets:", [ (d['name'], d['mm'], d['offsets']) for d in tum['alt_reads_detail'] ])