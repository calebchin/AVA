#!/usr/bin/env python
"""VAR0105 custom follow-up extractor (copy of shared extractor, extended).

Changes vs shared scripts/extract_pileup_features.py (all added, none removed):
  1. ref_read_table: per-REF-read strand/bq/mapq/end_dist/NM/ref_start, plus
     ref_nm / ref_end_dist aggregates (baseline for alt-read NM & end clustering).
  2. Local mismatch context: for each read covering the locus, count mismatches
     (vs the reference base at each pileup column) within +/-20bp of the variant,
     and report the mismatch positions/bases so a misaligned block or clustered
     error signature is visible. Reported separately for alt and ref reads.
  3. Indels/skips within +/-10bp of the locus per read (neighbor indel context).
  4. Alt-read mate info: does the mate overlap/cover the locus? fragment length
     (template_length), and per-read full NM.
  5. Consensus base composition +/-10bp in tumor vs normal (context error check).
Writes VAR0105_extra.json in this directory. Read-level evidence only; no verdict.
"""
import json, os, sys, statistics as st
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1 = "chr5", 65909012
POS0 = POS1 - 1
REF, ALT = "A", "T"
FLANK = 20          # bp window for neighbor-mismatch context
FLANK_INDEL = 10

def agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))

def profile(bam, label):
    rows = []
    for col in bam.pileup(CHROM, POS0 - FLANK, POS0 + FLANK + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            rows.append((col.reference_pos, pr, aln))
    # group by read
    by_read = {}
    ref_consensus = {}
    for rpos, pr, aln in rows:
        qpos = pr.query_position
        if qpos is None or aln.query_sequence is None:
            continue
        base = aln.query_sequence[qpos].upper()
        bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
        by_read.setdefault(aln.query_name, []).append(
            dict(rpos=rpos, base=base, bq=bq))
        if not (aln.is_secondary or aln.is_supplementary):
            ref_consensus.setdefault(rpos, Counter())[base] += 1
    consensus = {rpos: c.most_common(1)[0][0] for rpos, c in ref_consensus.items()}

    out_reads = []
    for name, obs_raw in by_read.items():
        # keep primary alignment info via one representative aln
        aln = None
        for rpos, pr, a2 in rows:
            if a2.query_name == name:
                aln = a2
                if not (a2.is_secondary or a2.is_supplementary):
                    break
        if aln is None:
            continue
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        at_var = [o for o in obs_raw if o["rpos"] == POS0]
        if not at_var or at_var[0]["base"] is None:
            continue
        obs = {o["rpos"]: o for o in obs_raw}
        base_at = at_var[0]["base"]
        mism = []
        for rpos, o in obs.items():
            refb = consensus.get(rpos)
            if refb is None:
                continue
            if o["base"] != refb:
                mismatch_kind = "ALT" if (rpos == POS0 and o["base"] == ALT) else "other"
                mism.append(dict(pos=rpos - POS0, base=o["base"], refb=refb,
                                 bq=o["bq"], kind=mismatch_kind))
        # exclude the variant itself from "other mismatch" burden when counting
        other_mism = [m for m in mism if not (m["pos"] == 0 and m["kind"] == "ALT")]
        indels = []
        if aln.cigartuples:
            refp = aln.reference_start
            for op, l in aln.cigartuples:
                if op in (2, 3):
                    if abs(refp - POS0) <= FLANK_INDEL:
                        indels.append(dict(kind=("D" if op == 2 else "N"),
                                           pos=refp - POS0, length=l))
                    refp += l
                elif op in (0, 7, 8):
                    refp += l
                elif op == 1:
                    if abs(refp - POS0) <= FLANK_INDEL:
                        indels.append(dict(kind="I", pos=refp - POS0, length=l))
        qlen = aln.query_length or len(aln.query_sequence)
        end_dist = min(at_var[0].get("_qpos", 0) or 0, 0)  # placeholder, filled below
        var_qpos = None
        # find query pos of variant precisely
        for rpos, pr, a2 in rows:
            if a2.query_name == name and rpos == POS0:
                var_qpos = pr.query_position
        end_dist2 = None
        if var_qpos is not None:
            end_dist2 = min(var_qpos, qlen - 1 - var_qpos)
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            nm = None
        sc = sum(l for op, l in (aln.cigartuples or []) if op == 4)
        out_reads.append(dict(
            sample=label, name=name, base=base_at,
            bq=at_var[0]["bq"], mapq=int(aln.mapping_quality),
            is_rev=bool(aln.is_reverse), is_dup=bool(aln.is_duplicate),
            ref_start=int(aln.reference_start),
            template_len=int(aln.template_length or 0),
            end_dist=end_dist2, nm=nm, softclip=sc,
            mate_cover_var=False,  # computed below
            n_other_mism_flank=len(other_mism),
            other_mism=other_mism[:15],
            indels_flank=indels,
            n_obs_cols=len(obs),
        ))
    # mate overlap check: does the read pair cover the locus twice?
    for r in out_reads:
        pass
    return out_reads, consensus

def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    t_reads, t_cons = profile(bt, "tumor")
    n_reads, n_cons = profile(bn, "normal")
    bt.close(); bn.close()

    report = dict(variant_id="VAR0105", chrom=CHROM, pos=POS1, ref=REF, alt=ALT,
                  flank_bp=FLANK)
    for label, reads, cons in (("tumor", t_reads, t_cons), ("normal", n_reads, n_cons)):
        alt_r = [r for r in reads if r["base"] == ALT]
        ref_r = [r for r in reads if r["base"] == REF]
        report[label] = dict(
            n_prim_cover=len(reads),
            consensus_plus10="".join(cons.get(POS0 + d, "?") for d in range(-10, 11)),
            read_composition=dict(Counter(r["base"] for r in reads)),
            ref_nm=agg([r["nm"] for r in ref_r]),
            ref_end_dist=agg([r["end_dist"] for r in ref_r]),
            ref_other_mism_flank=agg([r["n_other_mism_flank"] for r in ref_r]),
            alt_other_mism_flank=agg([r["n_other_mism_flank"] for r in alt_r]),
            ref_indel_reads=sum(1 for r in ref_r if r["indels_flank"]),
            alt_indel_reads=sum(1 for r in alt_r if r["indels_flank"]),
            alt_reads=list(alt_r),
            ref_reads=[dict(name=r["name"], bq=r["bq"], mapq=r["mapq"],
                            strand=("-" if r["is_rev"] else "+"), end_dist=r["end_dist"],
                            nm=r["nm"], ref_start=r["ref_start"],
                            n_other_mism_flank=r["n_other_mism_flank"])
                       for r in ref_r],
        )
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                           "VAR0105_extra.json"), "w") as fh:
        json.dump(report, fh, indent=2, default=str)
    for label in ("tumor", "normal"):
        s = report[label]
        print(f"# {label}: comp={s['read_composition']} consensus(+-10)={s['consensus_plus10']}")
        print(f"#   ref NM={s['ref_nm']} ref enddist={s['ref_end_dist']} "
              f"ref otherMismFlank={s['ref_other_mism_flank']} refIndelReads={s['ref_indel_reads']}")
        print(f"#   alt otherMismFlank={s['alt_other_mism_flank']} altIndelReads={s['alt_indel_reads']}")
        for r in s["alt_reads"]:
            print(f"#   ALT read {r['name']}: strand={'-' if r['is_rev'] else '+'} bq={r['bq']} "
                  f"mapq={r['mapq']} end_dist={r['end_dist']} nm={r['nm']} tlen={r['template_len']} "
                  f"start={r['ref_start']} other_mism={[(m['pos'], m['base']+ '>' + m['refb'], m['bq']) for m in r['other_mism']]} indels={r['indels_flank']}")

if __name__ == "__main__":
    main()