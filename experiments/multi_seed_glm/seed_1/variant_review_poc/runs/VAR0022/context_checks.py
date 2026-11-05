#!/usr/bin/env python
"""Custom context checks for VAR0022 chr11:115457796 G>A.
Adds: local consensus context around the locus, per-alt-read detail (mismatch
burden within the read, mate info), non-reference burden at neighboring
positions within +-30bp, and a recount of alt reads in the normal.
No reference fasta here, so 'consensus' = majority base among primary
mapq>=30 reads at each position. Positions relative to POS0 (0 = candidate).
"""
import os, sys, json
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr11", 115457796, "G", "A"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0022/context.json"


def pileup_cols(bam, start, end):
    return bam.pileup(CHROM, start, end, truncate=True, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0,
                      ignore_overlaps=False)

def primary(aln):
    return not (aln.is_secondary or aln.is_supplementary or aln.is_duplicate
                or aln.is_qcfail)

def consensus_map(bam, rel_lo, rel_hi):
    """position(rel) -> Counter of bases among primary mapq>=30 reads."""
    m = {}
    for col in pileup_cols(bam, POS0 + rel_lo, POS0 + rel_hi):
        c = Counter()
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if not primary(aln) or qpos is None or aln.query_sequence is None:
                continue
            if aln.mapping_quality < 30:
                continue
            c[aln.query_sequence[qpos].upper()] += 1
        m[col.reference_pos - POS0] = c
    return m

def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    report = {"locus": f"{CHROM}:{POS1}", "rel0": "candidate position"}

    # --- local consensus context, +-10bp, tumor ---
    cm = consensus_map(bt, -10, 11)
    ctx = ""
    for r in range(-10, 11):
        c = cm.get(r, {})
        ctx += (c.most_common(1)[0][0] if c else "N")
    report["tumor_consensus_ctx_21bp"] = ctx  # candidate = index 10

    # --- alt-read detail from tumor ---
    alt_reads = []
    for col in pileup_cols(bt, POS0, POS0 + 1):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            if aln.query_sequence[qpos].upper() != ALT:
                continue
            # map mismatches vs consensus over the whole read span
            mm = []
            for p in aln.get_aligned_pairs(matches_only=True):
                ref_pos_rel = p[0] - POS0
                cons = cm.get(ref_pos_rel)
                if not cons:
                    continue
                base = aln.query_sequence[p[1]].upper()
                maj = cons.most_common(1)[0][0]
                if base != maj and cons[base] < cons[maj]:
                    mm.append(ref_pos_rel)
            alt_reads.append(dict(
                name=aln.query_name, rev=aln.is_reverse, mapq=aln.mapping_quality,
                start=int(aln.reference_start), mate=int(aln.next_reference_start),
                cigar=aln.cigarstring, nm=aln.get_tag("NM") if aln.has_tag("NM") else None,
                other_mism_vs_consensus=mm))
    report["tumor_alt_reads"] = alt_reads

    # --- non-consensus burden at neighboring positions (tumor) ---
    nburden = {}
    for r, c in sorted(cm.items()):
        if not c:
            continue
        tot = sum(c.values())
        maj_b, maj_n = c.most_common(1)[0]
        nonmaj = tot - maj_n
        nburden[r] = dict(depth=tot, maj=maj_b, nonmaj=nonmaj,
                          alt_A=c.get("A", 0))
    report["tumor_neighbor_nonconsensus"] = nburden

    # --- normal: any A reads at the locus, at any base quality ---
    n_tot = n_alt = 0
    for col in pileup_cols(bn, POS0, POS0 + 1):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            n_tot += 1
            if aln.query_sequence[qpos].upper() == ALT:
                n_alt += 1
    report["normal_recount"] = dict(primary_reads=n_tot, alt_A=n_alt)

    # also with min_base_quality 0 but raw fetch of the normal at the site,
    # including overlapping mates deduped
    n_alt_raw = 0
    for r in bn.fetch(CHROM, POS0, POS0 + 1):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.query_sequence is None:
            continue
        for p in r.get_aligned_pairs(matches_only=True):
            if p[0] == POS0:
                if r.query_sequence[p[1]].upper() == ALT:
                    n_alt_raw += 1
                break
    report["normal_recount_any_mq_incl_qcfail_excluded"] = dict(reads_overlapping=n_alt_raw)

    with open(OUT, "w") as f:
        json.dump(report, f, indent=2)
    print(json.dumps(report, indent=2))
    bt.close(); bn.close()


main()