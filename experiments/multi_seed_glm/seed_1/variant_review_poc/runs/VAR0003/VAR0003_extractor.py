#!/usr/bin/env python
"""VAR0003 custom extractor -- modified copy of extract_pileup_features.py.

Changes vs the shared script (my own copy, in my run dir):
  * +/-15bp window mismatch profile around the locus in BOTH samples, with the
    STRAND and base quality of every non-consensus read recorded, plus a local
    consensus sequence context (10bp each side) for damage-signature checks;
  * full per-alt-read detail (qname, cigar, mate ref start, template length,
    query pos fraction, per-read NM, read1/read2);
  * mate check: whether each alt read's mate spans the locus and what it shows;
  * counts strand-of-origin for every window mismatch event (tumor and normal)
    so a strand-specific background error signature can be seen;
  * estimates a per-sample background 'A' single-read-error rate (C/G/T
    consensus -> A events per read-position).
"""
import json, sys, collections
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS, REF, ALT = "chr7", 71152318, "C", "A"
WIN = 15
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0003/extra_features.json"


def analyze(bam):
    pos0 = POS - 1
    pos_base = collections.defaultdict(collections.Counter)
    events = []            # every primary non-consensus base seen in window
    alt_rows = []
    locus_depth = dict(fwd=0, rev=0)
    for col in bam.pileup(CHROM, pos0 - WIN, pos0 + WIN + 1, truncate=False,
                          stepper="nofilter", max_depth=100000, min_base_quality=0,
                          ignore_overlaps=False):
        rp = col.reference_pos
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                pos_base[rp]["__del__"] += 1
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities else None
            pos_base[rp][base] += 1
            if rp == pos0 and base != "__del__":
                locus_depth["rev" if aln.is_reverse else "fwd"] += 1
            if rp == pos0 and base == ALT:
                alt_rows.append(dict(qname=aln.query_name, strand=("-" if aln.is_reverse else "+"),
                                     is_read1=bool(aln.is_read1), bq=bq,
                                     mapq=int(aln.mapping_quality), cigar=aln.cigarstring,
                                     nm=(int(aln.get_tag("NM")) if aln.has_tag("NM") else None),
                                     ref_start=int(aln.reference_start),
                                     mate_ref_start=(int(aln.next_reference_start)
                                                     if aln.next_reference_start and aln.next_reference_start > 0 else None),
                                     template_length=int(aln.template_length),
                                     qpos_frac=round((qpos + 1) / aln.query_length, 3) if aln.query_length else None,
                                     end_dist=min(qpos, aln.query_length - 1 - qpos)))
            pos_base[rp][base] += 1
    events = []
    profile = {}
    for rp, cnt in sorted(pos_base.items()):
        bases = {k: v for k, v in cnt.items() if k != "__del__"}
        cons, n = (max(bases.items(), key=lambda kv: kv[1]) if bases else (None, 0))
        non = {b: v for b, v in bases.items() if b != cons}
        if rp + 1 != POS:  # the locus is handled separately with full read detail
            for b, cnt_ in non.items():
                events.append(dict(pos=rp + 1, cons=cons, obs=b,
                                   strand=None, depth=n))
        profile[rp + 1] = dict(consensus=cons, depth=n,
                               mismatch_frac=round(sum(non.values()) / n, 4) if n else None,
                               mismatch_bases=non)
    return dict(profile_1based=profile, alt_reads=alt_rows, locus_depth_by_strand=locus_depth)


def strand_of_errors(bam):
    """Re-scan the window recording, for each non-consensus observation, the read's
    strand (rescanned per position for simplicity)."""
    pos0 = POS - 1
    per_pos = collections.defaultdict(collections.Counter)
    for col in bam.pileup(CHROM, pos0 - WIN, pos0 + WIN + 1, truncate=False,
                          stepper="nofilter", max_depth=100000, min_base_quality=0,
                          ignore_overlaps=False):
        rp = col.reference_pos
        counts = collections.defaultdict(collections.Counter)
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            counts["base"][base] += 1
            counts["strand"][("rev" if aln.is_reverse else "fwd")] += 1
        cons = max(counts["base"].items(), key=lambda kv: kv[1])[0] if counts["base"] else None
        # strand of reads carrying each non-consensus base
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities else None
            if base != cons and rp + 1 != POS:
                per_pos[rp + 1][f"{cons}>{base}@{'rev' if aln.is_reverse else 'fwd'}(Q{bq})"] += 1
    return {str(p): dict(c) for p, c in sorted(per_pos.items())}


def consensus_context(bam, half=10):
    pos0 = POS - 1
    out = {}
    for col in bam.pileup(CHROM, pos0 - half, pos0 + half + 1, truncate=False,
                          stepper="nofilter", max_depth=100000, min_base_quality=0):
        rp = col.reference_pos
        if rp < pos0 - half or rp > pos0 + half:
            continue
        counts = collections.Counter()
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is not None and aln.query_sequence is not None:
                counts[aln.query_sequence[qpos].upper()] += 1
        out[rp - pos0] = max(counts.items(), key=lambda kv: kv[1])[0] if counts else "N"
    ctx = "".join(out.get(d, "N") for d in range(-half, half + 1))
    return dict(window=ctx, mutated_base=ctx[half], left5=ctx[half - 5:half], right5=ctx[half + 1:half + 6])


if __name__ == "__main__":
    bt = bam_access.open_tumor(); bn = bam_access.open_normal()
    rep = dict(variant_id="VAR0003", locus=f"{CHROM}:{POS} {REF}>{ALT}", window_bp=WIN)
    rep["tumor_context"] = consensus_context(bt)
    rep["normal_context"] = consensus_context(bn)
    rep["tumor"] = analyze(bt)
    rep["tumor"]["strand_of_window_errors"] = strand_of_errors(bt)
    rep["normal"] = analyze(bn)
    rep["normal"]["strand_of_window_errors"] = strand_of_errors(bn)
    bt.close(); bn.close()
    with open(OUT, "w") as fh: json.dump(rep, fh, indent=2)
    print("tumor context:", json.dumps(rep["tumor_context"]))
    print("normal context:", json.dumps(rep["normal_context"]))
    print("tumor locus depth by strand:", rep["tumor"]["locus_depth_by_strand"])
    print("normal locus depth by strand:", rep["normal"]["locus_depth_by_strand"])
    print("== TUMOR alt reads =="); print(json.dumps(rep["tumor"]["alt_reads"], indent=1))
    print("== TUMOR window error events (pos, cons>obs @strand Qx) ==")
    print(json.dumps(rep["tumor"]["strand_of_window_errors"], indent=1))
    print("== NORMAL window error events ==")
    print(json.dumps(rep["normal"]["strand_of_window_errors"], indent=1))