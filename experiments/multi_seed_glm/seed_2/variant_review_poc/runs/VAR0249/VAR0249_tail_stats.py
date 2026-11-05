#!/usr/bin/env python
"""VAR0249 custom check 3: quantify tail-restriction of the alt vs the locus
background, and persist fragment/mate concordance as JSON for evidence.json."""
import json, sys
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS, REF, ALT = "chr9", 131328480, "A", "G"
pos0 = POS - 1


def base_at(aln, pos0):
    if aln.reference_start > pos0 or (aln.reference_end or 0) <= pos0:
        return None
    if aln.query_sequence is None:
        return None
    for pair in aln.get_aligned_pairs():
        if pair[1] == pos0 and pair[0] is not None:
            q = pair[0]
            bq = int(aln.query_qualities[q]) if aln.query_qualities is not None else None
            return aln.query_sequence[q].upper(), bq, q
    return None


def collect(bam):
    frags = {}
    allreads = []
    for aln in bam.fetch(CHROM, pos0, POS):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        b = base_at(aln, pos0)
        qlen = aln.query_length or 0
        rec = dict(qname=aln.query_name, base=(b[0] if b else None),
                   bq=(int(b[1]) if b else None), qpos=(b[2] if b else None),
                   qlen=qlen, end_dist=(min(b[2], qlen - 1 - b[2]) if b else None),
                   mapq=int(aln.mapping_quality),
                   rev=bool(aln.is_reverse), read2=bool(aln.is_read2),
                   nm=(int(aln.get_tag("NM")) if aln.has_tag("NM") else None),
                   ref_start=int(aln.reference_start) + 1, ref_end=int(aln.reference_end))
        allreads.append(rec)
        frags.setdefault(aln.query_name, []).append(rec)
    return allreads, frags


def analyze(tag, bam):
    reads, frags = collect(bam)
    alt_reads = [r for r in reads if r["base"] == ALT]
    ref_reads = [r for r in reads if r["base"] == REF]
    ed_bg = Counter()
    for r in ref_reads:
        ed_bg["le5" if r["end_dist"] <= 5 else "le10" if r["end_dist"] <= 10 else "gt10"] += 1
    ed_alt = Counter()
    for r in alt_reads:
        ed_alt["le5" if r["end_dist"] <= 5 else "le10" if r["end_dist"] <= 10 else "gt10"] += 1
    # expected alt reads OUTSIDE the tail zone if the allele were real and
    # position-in-read were distributed like the ref background
    frac_gt10 = ed_bg["gt10"] / len(ref_reads)
    exp_alt_gt10 = frac_gt10 * len(alt_reads)
    # fragment-level records for every fragment with an alt read
    alt_frag_records = []
    for qname, rs in frags.items():
        if any(r["base"] == ALT for r in rs):
            alt_frag_records.append(dict(qname=qname, reads=rs,
                                         mates_concordant=(len(rs) == 1 or None),
                                         alt_only_on_one_read=(sum(1 for r in rs if r["base"] == ALT),)))
    out = dict(
        sample=tag,
        ref_read_count=len(ref_reads),
        ref_enddist_counts=dict(ed_bg, **{"frac_le5": round(ed_bg["le5"] / len(ref_reads), 3),
                                          "frac_le10": round(ed_bg["le10"] / len(ref_reads), 3),
                                          "frac_gt10": round(ed_bg["gt10"] / len(ref_reads), 3)}),
        alt_enddist_counts=dict(ed_alt),
        alt_reads_all_read2=all(r["read2"] for r in alt_reads),
        alt_reads_all_within_last10_of_read=all(r["end_dist"] <= 10 for r in alt_reads),
        alt_max_end_dist=max(r["end_dist"] for r in alt_reads),
        expected_alt_reads_outside_tailzone_if_real=round(exp_alt_gt10, 2),
        observed_alt_reads_outside_tailzone=ed_alt["gt10"],
        alt_frag_records=alt_frag_records,
        ref_read2_fraction=round(sum(1 for r in ref_reads if r["read2"]) / len(ref_reads), 3),
    )
    # binomial tail prob of observing 0 alts outside tailzone given real-variant
    # position distribution (ref background)
    from math import comb
    n = len(alt_reads)
    p_gt10 = frac_gt10
    out["prob_all_alts_in_tailzone_if_real"] = round((1 - p_gt10) ** n, 6)
    return out


r = dict()
r["tumor_tail_analysis"] = analyze("tumor", bam_access.open_tumor())
r["normal_tail_analysis"] = analyze("normal", bam_access.open_normal())
out_path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0249/derived_tail_and_mates.json"
with open(out_path, "w") as fh:
    json.dump(r, fh, indent=2)
print(json.dumps(r, indent=2))