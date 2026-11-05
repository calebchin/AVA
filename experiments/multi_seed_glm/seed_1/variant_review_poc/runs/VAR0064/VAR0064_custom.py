#!/usr/bin/env python
"""VAR0064 custom read-level view. Adds baseline comparison of REF vs ALT reads
(NM, softclip, read-position of locus, mapq stratification), alt-read mismatch
patterns vs local reference, and a +/-50bp neighborhood alt spectrum."""
import json, os, sys, statistics as st, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr1", 13372097, "C", "T"
POS0 = POS1 - 1

def get_ref_seq(bam):
    # fetch reference bases around locus from the alignment file's reference
    it = bam.fetch(CHROM, POS0 - 60, POS0 + 61, multiple_iterators=False)
    return None  # no ref fasta attached; use read-consensus of high-MQ ref reads instead

def profile(bam, tag):
    reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            qpos = pr.query_position
            r = dict(dup=aln.is_duplicate)
            r["base"] = aln.query_sequence[qpos].upper() if qpos is not None else None
            r["bq"] = int(aln.query_qualities[qpos]) if qpos is not None and aln.query_qualities is not None else None
            qlen = aln.query_length or len(aln.query_sequence)
            r["qlen"] = qlen
            r["end_dist"] = min(qpos, qlen + aln.cigartuples and None or None) if False else None
            if qpos is not None:
                r["end_dist"] = min(qpos, qlen - 1 - qpos)
            r["mapq"] = int(aln.mapping_quality)
            r["nm"] = None
            try:
                r["nm"] = int(aln.get_tag("NM"))
            except KeyError:
                pass
            r["softclip"] = sum(l for op, l in (aln.cigartuples or []) if op == 4)
            r["ins"] = sum(l for op, l in (aln.cigartuples or []) if op == 1)
            r["del"] = sum(l for op, l in (aln.cigartuples or []) if op == 2)
            r["rev"] = aln.is_reverse
            r["ref_start"] = int(aln.reference_start)
            r["aln"] = aln
            reads.append(r)
    prim = [r for r in reads if not r["dup"] and r["base"] is not None]
    return reads, prim

def summarize(prim, tag, out):
    ref_r = [r for r in prim if r["base"] == REF]
    alt_r = [r for r in prim if r["base"] == ALT]
    for label, grp in (("ref", ref_r), ("alt", alt_r)):
        if not grp:
            out[f"{tag}_{label}_n"] = 0
            continue
        ed = [r["end_dist"] for r in grp if r["end_dist"] is not None]
        out[f"{tag}_{label}_n"] = len(grp)
        out[f"{tag}_{label}_enddist_med"] = st.median(ed) if ed else None
        out[f"{tag}_{label}_within30"] = sum(1 for d in ed if d <= 30)
        out[f"{tag}_{label}_within10"] = sum(1 for d in ed if d <= 10)
        out[f"{tag}_{label}_nm"] = dict(
            med=st.median([r["nm"] for r in grp if r["nm"] is not None]),
            min=min([r["nm"] for r in grp if r["nm"] is not None]),
            max=max([r["nm"] for r in grp if r["nm"] is not None]),
            le1=sum(1 for r in grp if r["nm"] is not None and r["nm"] <= 1),
        )
        out[f"{tag}_{label}_softclip_gt0"] = sum(1 for r in grp if r["softclip"] > 0)
        out[f"{tag}_{label}_indel_reads"] = sum(1 for r in grp if r["ins"] + r["del"] > 0)
        out[f"{tag}_{label}_qlen"] = dict(min=min(r["qlen"] for r in grp), max=max(r["qlen"] for r in grp),
                                          med=st.median([r["qlen"] for r in grp]))
        out[f"{tag}_{label}_mapq_strata"] = dict(
            mq0=sum(1 for r in grp if r["mapq"] == 0),
            mq1_19=sum(1 for r in grp if 0 < r["mapq"] < 20),
            mq20_39=sum(1 for r in grp for _ in [0] if 20 <= r["mapq"] < 40),
            mq40p=sum(1 for r in grp if r["mapq"] >= 40),
        )
    return ref_r, alt_r

def alt_detail(bam, tag, out):
    reads, prim = profile(bam, tag)
    ref_r, alt_r = summarize(prim, tag, out)
    # build local consensus (high-MQ ref reads) to locate mismatch patterns
    window = 40
    # consensus reference bases in window from high-MQ (>=40) ref reads
    cons = {}
    for col in bam.pileup(CHROM, POS0 - window, POS0 + window + 1, truncate=False, stepper="nofilter",
                          max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        refpos = col.reference_pos
        votes = collections.Counter()
        for pr in col.pileups:
            aln = pr.alignment
            if aln.mapping_quality >= 40 and not (aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail):
                if pr.query_position is not None:
                    votes[aln.query_sequence[pr.query_position].upper()] += 1
        if votes:
            cons[refpos] = votes.most_common(1)[0][0]
    # per alt-read: mismatches & indels within window vs consensus
    rows = []
    for r in alt_r:
        aln = r["aln"]
        mm = []
        indels = []
        for op, l in (aln.cigartuples or []):
            if op in (1, 2):
                indels.append((op, l))
        seq = aln.query_sequence
        quals = aln.query_qualities
        pairs = aln.get_aligned_pairs(matches_only=True)
        for q, rp in pairs:
            if rp is None or q is None:
                continue
            if abs(rp - POS0) <= window and rp in cons:
                b = seq[q].upper()
                if b != cons[rp]:
                    mm.append((rp - POS0, b, cons[rp], int(quals[q])))
        rows.append(dict(start=r["ref_start"], mapq=r["mapq"], bq=r["bq"], end_dist=r["end_dist"],
                         nm=r["nm"], softclip=r["softclip"], rev=("rev" if r["rev"] else "fwd"),
                         mism_in_win=[m[0] for m in mm], mismatch_count_win=len(mm), indels=indels,
                         site_bq=r["bq"]))
    out[f"{tag}_alt_win_mismatch_patterns"] = rows
    # count alt reads sharing identical within-window mismatch signatures
    sigs = collections.Counter(tuple(sorted(m["mism_in_win"])) for m in rows)
    out[f"{tag}_alt_win_sig_counts"] = {" ".join(map(str, s)): c for s, c in sigs.items()}
    # neighborhood: alt (T) fraction at each nearby position (context/co-occurring variant)
    nb = []
    for pos in range(POS0 - 30, POS0 + 31):
        cnt = collections.Counter()
        for c in bam.pileup(CHROM, pos, pos + 1, truncate=True, stepper="nofilter",
                            max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
            if c.reference_pos != pos:
                continue
            for pr in c.pileups:
                aln = pr.alignment
                if aln.is_secondary or aln.is_supplementary or aln.is_qcfail or aln.is_duplicate:
                    continue
                if pr.query_position is not None and int(aln.mapping_quality) >= 20:
                    cnt[aln.query_sequence[pr.query_position].upper()] += 1
        if sum(cnt.values()) > 0:
            nb.append(dict(pos=pos - POS0, cov=sum(cnt.values()),
                           t=cnt.get("T", 0), c=cnt.get("C", 0),
                           a=cnt.get("A", 0), g=cnt.get("G", 0)))
    out[f"{tag}_neighborhood"] = nb
    return ref_r, alt_r

def main():
    out = dict(locus=f"{CHROM}:{POS1}", ref=REF, alt=ALT)
    bt = bam_access.open_tumor()
    ref_t, alt_t = alt_detail(bt, "tumor", out)
    bt.close()
    bn = bam_access.open_normal()
    ref_n, alt_n = alt_detail(bn, "normal", out)
    bn.close()
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0064/custom_evidence.json", "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    print(json.dumps({k: v for k, v in out.items() if not k.endswith("neighborhood") and k != "tumor_alt_win_mismatch_patterns" and k != "normal_alt_win_mismatch_patterns"}, indent=1, default=str))

if __name__ == "__main__":
    main()