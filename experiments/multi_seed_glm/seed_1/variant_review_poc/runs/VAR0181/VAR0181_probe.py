#!/usr/bin/env python
"""Custom read-level probe for VAR0181 (chr13:45114780 T>C).

Adds to the shared extractor:
 - reference context pileup +/-6 bp around the locus (error-prone context check)
 - full per-read detail for every ALT read (tumor + normal): CIGAR, read length,
   start, end distance, NM, softclip
 - local mismatch profile of each ALT read vs. the per-position pileup consensus
   within a +/-21bp window (shared mismatch patterns -> misalignment)
 - baseline local mismatch noise: fraction of ALL reads at the site with >0
   mismatches in the window
 - ALT-C counts at every other position in +/-30bp (error-cluster check)
Blind read-level judgement only; no labels or annotations are read.
"""
import json, os, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr13", 45114780, "T", "C"
POS0 = POS1 - 1
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence.json")

def softclip(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)

def is_primary(aln):
    return not (aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail or aln.is_unmapped)

def pileup_counts(bam, half, off_lo, off_hi):
    """Per-position base counters for [POS0+off_lo, POS0+off_hi] in ONE pileup call."""
    counters = {off: collections.Counter() for off in range(off_lo, off_hi + 1)}
    for col in bam.pileup(CHROM, POS0 + off_lo, POS0 + off_hi + 1,
                          stepper="nofilter", max_depth=100000,
                          min_base_quality=0):
        off = col.reference_pos - POS0
        if off not in counters:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if not is_primary(aln) or pr.query_position is None:
                continue
            counters[off][aln.query_sequence[pr.query_position].upper()] += 1
    return counters

def profile(bam, label):
    res = {"sample": label}
    # consensus context +/-6 bp (single pileup window)
    ctx = pileup_counts(bam, 30, -6, 6)
    res["context_pileup_start_pos_0based"] = POS0 - 6
    res["context_consensus"] = "".join(
        max(ctx[i], key=ctx[i].get) if ctx[i] else "?" for i in range(-6, 7))
    res["context_counts"] = {"%+d" % off: dict(ctx[off]) for off in sorted(ctx)}
    refbase = max(ctx[0], key=ctx[0].get) if ctx[0] else REF

    def detail(aln):
        mms = []
        for qpos, rpos in aln.get_aligned_pairs(matches_only=True):
            if qpos is None or rpos is None:
                continue
            if abs(rpos - POS0) > 21:
                continue
            b = aln.query_sequence[qpos].upper()
            c = ctx.get(rpos - POS0)
            rb = max(c, key=c.get) if c else None
            if rb and b != rb:
                bq = int(aln.query_qualities[qpos]) if aln.query_qualities else None
                mms.append(dict(off=rpos - POS0, base=b, consensus=rb, bq=bq))
        return mms

    alt_reads, other_reads, mismatch_counts = [], [], []
    alns = [a for a in bam.fetch(CHROM, POS0 - 21, POS0 + 22) if is_primary(a)]
    for aln in alns:
        qpos = next((q for q, r in aln.get_aligned_pairs(matches_only=True)
                     if r == POS0), None)
        base = bq = None
        if qpos is not None:
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities else None
        entry = dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                     rev=bool(aln.is_reverse), start_1based=aln.reference_start + 1,
                     end_1based=aln.reference_end, cigar=aln.cigarstring,
                     rlen=aln.query_length,
                     nm=(int(aln.get_tag("NM")) if aln.has_tag("NM") else None),
                     softclip=softclip(aln),
                     end_dist=(min(qpos, aln.query_length - 1 - qpos)
                               if qpos is not None else None))
        mm = detail(aln)
        mismatch_counts.append(len(mm))
        if base == ALT:
            entry["local_mismatches_vs_consensus_pm21"] = mm
            alt_reads.append(entry)
        elif base == refbase:
            entry["nm_local_mismatch_sites"] = len(mm)
            other_reads.append(entry)
        else:
            entry["base_note"] = "other"
            other_reads.append(entry)
    res["window_reads_pm21_total"] = len(alns)
    res["window_reads_with_ge1_mismatch_pm21"] = sum(1 for m in mismatch_counts if m)
    res["window_nonref_mismatch_sites_total"] = sum(mismatch_counts) - \
        sum(len(r.get("local_mismatches_vs_consensus_pm21", [])) for r in alt_reads)
    res["alt_reads_detail"] = alt_reads
    res["n_alt"] = len(alt_reads)
    res["n_ref"] = sum(1 for r in other_reads if r["base"] == refbase)
    res["other_base_reads"] = [r for r in other_reads if r.get("base_note")]
    # ALT-C counts at every other position +/-30bp (error-cluster check)
    wide = pileup_counts(bam, 60, -30, 30)
    hits = collections.Counter({off: c[ALT] for off, c in wide.items() if c.get(ALT)})
    res["c_alt_counts_pm30_excl_pos0"] = {"%+d" % k: v for k, v in sorted(hits.items()) if k != 0}
    return res

def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    rep = dict(variant_id="VAR0181", locus="chr13:%d" % POS1, ref=REF, alt=ALT,
               note="Custom probe output; read-level only, no labels/annotations read.")
    rep["tumor"] = profile(bt, "tumor")
    rep["normal"] = profile(bn, "normal")
    bt.close(); bn.close()
    out_path = OUT
    with open(out_path, "w") as fh:
        json.dump(rep, fh, indent=2)
    sys.stderr.write("wrote %s\n" % out_path)
    print(json.dumps(rep, indent=2))

if __name__ == "__main__":
    main()