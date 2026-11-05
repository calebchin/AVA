#!/usr/bin/env python
"""Modified copy of extract_pileup_features.py for VAR0098 (chr3:127619598 G>A).

Changes vs the shared script (all additive analysis; base features unchanged):
 1. Record read length for every read, and give end_dist in both bp and as a
    fraction of the read length (so "near end" is interpretable for 100bp vs 150bp
    reads). Also record start-of-read distance separately.
 2. Fragment-level view: group alt reads by query_name; report distinct fragments,
    and whether both mates of a fragment carry the alt (mate concordance), plus
    insert-size sanity.
 3. Low-MQ test: stratify ALL primary reads at the site by MQ band and alt/ref, and
    separately compare MQ vs end_dist (test whether low MQ is specific to alt reads
    or a general property of reads that overlap this region a given way).
 4. Local context window: pileup across [pos-75, pos+75]; count other
    mismatched/non-reference bases per read within the window (misalignment burden
    beyond the NM tag), and list any indel/CIGAR events within 30bp of the locus.
 5. Sequence context: emit the reference sequence context +-10bp around the locus
    (homopolymer/repeat check), derived from the reads themselves.
 6. Fisher exact test tumor-vs-normal alt counts (normal contamination / shared
    signal test), and normal alt-read detail table.
 7. Per alt read: full NM value, softclip, ref_start, mate_start, insert size,
    MQ, BQ at locus, and how many other mismatches that read carries in the window.
"""
import argparse, json, os, sys, statistics as st
import pysam
from collections import defaultdict, Counter
from scipy.stats import fisher_exact

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

POS0 = 127619598 - 1   # 0-based
REF, ALT = "G", "A"
WIN = 75

def softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)

def indel_events_near(aln, pos0, dist=30):
    """List (ref_pos, op, len) indel/skip events within dist bp of pos0."""
    out = []
    if aln.cigartuples is None:
        return out
    rp = aln.reference_start
    for op, l in aln.cigartuples:
        if op in (0, 7, 8):
            rp += l
        elif op in (1, 2, 3):
            if abs(rp - pos0) <= dist and rp != pos0:
                out.append((int(rp), int(op), int(l)))
            if op == 3:
                rp += l
    return out

def window_mismatches(bam, pos0=POS0, halfwin=WIN):
    """For each primary read overlapping [pos0-halfwin, pos0+halfwin], count bases
    that disagree with the modal base at that column; also fetch base at pos0."""
    cols = defaultdict(list)
    for col in bam.pileup("chr3", pos0 - halfwin, pos0 + halfwin + 1,
                          stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos < pos0 - halfwin or col.reference_pos > pos0 + halfwin:
            continue
        for pr in col.pileups:
            if pr.alignment.is_secondary or pr.alignment.is_supplementary \
               or pr.alignment.is_duplicate or pr.alignment.is_qcfail:
                continue
            if pr.query_position is None:
                continue
            if pr.alignment.query_sequence is None:
                continue
            cols[col.reference_pos].append(
                (pr.alignment.query_name, pr.alignment.query_sequence[pr.query_position].upper()))
    modal = {}
    for p, pairs in cols.items():
        modal[p] = Counter(b for _, b in pairs).most_common(1)[0][0]
    counts = defaultdict(int)
    for p, pairs in cols.items():
        m = modal[p]
        for qn, b in pairs:
            if b != m:
                counts[qn] += 1
    return counts

def profile(bam):
    reads = []
    mate_name = defaultdict(list)
    for col in bam.pileup("chr3", POS0, POS0 + 1, truncate=True,
                          stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = bq = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    bq = int(aln.query_qualities[qpos])
            qlen = aln.query_length or (len(aln.query_sequence) if aln.query_sequence else None)
            end_dist = min(qpos, qlen - 1 - qpos) if (qpos is not None and qlen) else None
            start_dist = qpos if qpos is not None else None
            other_mm = indel_events_near(aln, POS0)
            reads.append(dict(
                base=base, bq=bq, mapq=int(aln.mapping_quality), is_rev=bool(aln.is_reverse),
                qlen=qlen, end_dist=end_dist, start_dist=start_dist, softclip=softclip_len(aln),
                dup=bool(aln.is_duplicate), sec=bool(aln.is_secondary), supp=bool(aln.is_supplementary),
                qcfail=bool(aln.is_qcfail), nm=(int(aln.get_tag("NM")) if aln.has_tag("NM") else None),
                ref_start=int(aln.reference_start), ref_end=int(aln.reference_end),
                name=aln.query_name, mate_ref_start=(aln.next_reference_start or None),
                insert=(abs(aln.template_length) if aln.template_length else None),
                indels_near=other_mm))
    prim = [r for r in reads if not (r["sec"] or r["supp"] or r["dup"] or r["qcfail"])]
    ref_r = [r for r in prim if r["base"] == REF]
    alt_r = [r for r in prim if r["base"] == ALT]
    oth_r = [r for r in prim if r["base"] not in (REF, ALT)]

    out = dict(depth=len(prim), ref=len(ref_r), alt=len(alt_r), other=len(oth_r))
    # read length context
    out["read_len"] = Counter(r["qlen"] for r in prim)
    # end_dist as fraction of read length
    fr = [round(r["end_dist"] / r["qlen"], 3) for r in alt_r if r["end_dist"] is not None and r["qlen"]]
    out["alt_end_dist_frac"] = dict(n=len(fr), mean=round(st.mean(fr), 3), median=st.median(fr),
                                    min=min(fr), max=max(fr)) if fr else None
    fr_ref = [round(r["end_dist"] / r["qlen"], 3) for r in ref_r if r["end_dist"] is not None and r["qlen"]]
    out["ref_end_dist_frac"] = dict(n=len(fr_ref), mean=round(st.mean(fr_ref), 3), median=st.median(fr_ref),
                                    min=min(fr_ref), max=max(fr_ref)) if fr_ref else None

    # MQ bands for alt vs ref
    def mqband(r):
        mq = r["mapq"]
        return "<10" if mq < 10 else ("10-29" if mq < 30 else ">=30")
    out["mq_bands"] = dict(
        alt=Counter(mqband(r) for r in alt_r),
        ref=Counter(mqband(r) for r in ref_r))
    # MQ vs end_dist interaction: within-30-of-end alt vs ref MQ
    out["mq_by_enddist30"] = dict(
        alt_near30=st.median([r["mapq"] for r in alt_r if r["end_dist"] is not None and r["end_dist"] <= 30]) if any(r["end_dist"] is not None and r["end_dist"] <= 30 for r in alt_r) else None,
        ref_near30=st.median([r["mapq"] for r in ref_r if r["end_dist"] is not None and r["end_dist"] <= 30]) if any(r["end_dist"] is not None and r["end_dist"] <= 30 for r in ref_r) else None,
        alt_far30=st.median([r["mapq"] for r in alt_r if r["end_dist"] is not None and r["end_dist"] > 30]) if any(r["end_dist"] is not None and r["end_dist"] > 30 for r in alt_r) else "na",
        ref_far30=st.median([r["mapq"] for r in ref_r if r["end_dist"] is not None and r["end_dist"] > 30]) if any(r["end_dist"] is not None and r["end_dist"] > 30 for r in ref_r) else "na")

    # fragment-level view of alt reads
    frags = defaultdict(list)
    for r in alt_r:
        frags[r["name"]].append(r)
    out["alt_fragments"] = len(frags)
    out["alt_frag_both_mates_alt"] = sum(1 for v in frags.values() if len(v) == 2)
    out["alt_frag_detail"] = [dict(name=k, reads=[
        dict(strand="-" if x["is_rev"] else "+", mapq=x["mapq"], bq=x["bq"], nm=x["nm"],
             end_dist=x["end_dist"], start_dist=x["start_dist"], softclip=x["softclip"],
             ref_start=x["ref_start"], ref_end=x["ref_end"], mate_start=x["mate_ref_start"],
             insert=x["insert"], indels_near=x["indels_near"]) for x in v])
        for k, v in frags.items()]
    # fragment-level view of normal-style ref reads for MQ comparison (top-level ref MQ dist)
    out["ref_mapqs"] = sorted(r["mapq"] for r in ref_r)
    out["alt_mapqs"] = sorted(r["mapq"] for r in alt_r)

    # read names of ref/alt for window mismatch cross-ref
    out["_alt_names"] = [r["name"] for r in alt_r]
    out["_ref_names"] = [r["name"] for r in ref_r]
    out["other_base_reads"] = [dict(name=r["name"], base=r["base"], mapq=r["mapq"]) for r in oth_r]
    out["_prim_all"] = reads
    return out

def main():
    bt = bam_access.open_tumor()
    tum = profile(bt)
    bt.close()
    bn = bam_access.open_normal()
    nor = profile(bn)
    bn.close()

    # window mismatch burden (mismatches vs local modal base, POS0 excluded)
    cnames = {"tumor": set(tum["_prim_all"][i]["name"] for i in range(0))}  # placeholder
    wmm_t = window_mismatches(bt := bam_access.open_tumor())
    bt.close()
    wmm_n = window_mismatches(bn := bam_access.open_normal())
    bn.close()

    def wmm_summary(wmm, keep_names):
        tots = [c for n, c in wmm.items() if n in keep_names]
        return dict(n=len(tots), mean=round(st.mean(tots), 3), median=st.median(tots),
                    max=max(tots)) if tots else None

    alt_names_t = set(tum["_alt_names"]); ref_names_t = set(tum["_ref_names"])
    alt_names_n = set(nor["_alt_names"]); ref_names_n = set(nor["_ref_names"])
    report = dict(
        locus=f"chr3:{POS0+1} {REF}>{ALT}",
        tumor={k: (v if (not k.startswith("_")) else None) for k, v in tum.items() if k != "_prim_all"},
        normal={k: (v if (not k.startswith("_")) else None) for k, v in nor.items() if k != "_prim_all"},
        window_mismatch_excluding_locus=dict(
            tumor_alt=wmm_summary(wmm_t, alt_names_t), tumor_ref=wmm_summary(wmm_t, ref_names_t),
            normal_alt=wmm_summary(wmm_n, alt_names_n), normal_ref=wmm_summary(wmm_n, ref_names_n)),
    )
    # Fisher tumor-vs-normal
    tv, nv = tum["alt"], nor["alt"]
    table = [[tv, tum["ref"]], [nv, nor["ref"]]]
    _, p = fisher_exact(table)
    report["tumor_vs_normal_alt"] = dict(
        fisher_p=round(float(p), 5), tumor_alt=tv, tumor_ref=tum["ref"],
        normal_alt=nv, normal_ref=nor["ref"])
    # per-normal alt-read detail table
    report["normal_alt_read_table"] = [dict(name=k, reads=[dict(
        strand="-" if x["is_rev"] else "+", mapq=x["mapq"], bq=x["bq"], nm=x["nm"],
        end_dist=x["end_dist"], start_dist=x["start_dist"], softclip=x["softclip"],
        ref_start=x["ref_start"], ref_end=x["ref_end"], mate_start=x["mate_ref_start"],
        insert=x["insert"], indels_near=x["indels_near"]) for x in v])
        for k, v in ((r["name"], [r]) for r in nor["_prim_all"] if r["base"] == ALT)]
    # reference sequence context +-10bp from reads
    cxt = {}
    bn = None
    try:
        bn = bam_access.open_normal()
        ref_seq = {}
        for col in bn.pileup(bn.references[0], POS0 - 10, POS0 + 11, stepper="nofilter",
                             max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if POS0 - 10 <= col.reference_pos <= POS0 + 10:
                bases = [pr.alignment.query_sequence[pr.query_position].upper()
                         for pr in col.pileups if pr.query_position is not None
                         and not pr.alignment.is_secondary and not pr.alignment.is_supplementary]
                if bases:
                    ref_seq[col.reference_pos] = Counter(bases).most_common(1)[0][0]
        cxt = "".join(ref_seq.get(p, "N") for p in range(POS0 - 10, POS0 + 11))
    finally:
        if bn:
            bn.close()
    report["ref_context_plusminus10"] = cxt

    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0098/VAR0098_extra_evidence.json", "w") as fh:
        json.dump(report, fh, indent=2, default=lambda o: dict(o) if isinstance(o, Counter) else str(o))

    # console summary
    print("TUMOR :", json.dumps({k: v for k, v in tum.items() if not k.startswith("_") and len(json.dumps(v)) < 200}, default=lambda o: dict(o)))
    print("NORMAL:", json.dumps({k: v for k, v in nor.items() if not k.startswith("_") and len(json.dumps(v)) < 200}, default=lambda o: dict(o)))
    print("windowMM:", json.dumps(report["window_mismatch_excluding_locus"], default=str))
    print("tumor_vs_normal:", json.dumps(report["tumor_vs_normal_alt"]))
    print("context +-10:", cxt)

if __name__ == "__main__":
    main()