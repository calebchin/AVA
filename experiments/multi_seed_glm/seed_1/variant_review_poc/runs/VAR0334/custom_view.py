#!/usr/bin/env python
"""Custom supplementary view for VAR0334 (v2).

For each primary read carrying the ALT allele at the locus, rebuild its
aligned (ref_pos -> read base) from the CIGAR and compare every aligned base
against the pileup consensus at that position, to ask whether the OTHER
mismatches on the alt reads cluster near the locus (misalignment/damage
signature) and whether the alt base sits at a particular read cycle.
Also: consensus ref context around the locus, and a wider +/-50bp scan for
positions whose minority allele is carried ONLY by (or mostly by) reverse
reads (damage-like pattern).
"""
import os, sys, json
from collections import defaultdict, Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr14", 85048685
POS0 = POS1 - 1
REF, ALT = "G", "A"


def consensus_map(bam, start, end):
    """ref_pos0 -> Counter(base -> count) over primary reads, BQ>=15."""
    cons = defaultdict(Counter)
    for col in bam.pileup(CHROM, start, end, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=15, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            if aln.query_qualities and aln.query_qualities[qp] < 15:
                continue
            cons[col.reference_pos][aln.query_sequence[qp].upper()] += 1
    return cons


def aligned_pairs_norefbam(aln):
    """(ref_pos0, query_pos) for M/=/X ops only, from CIGAR (no reference needed)."""
    out = []
    rp = aln.reference_start
    qp = 0
    for op, ln in (aln.cigartuples or []):
        if op in (0, 7, 8):  # M, =, X
            out.extend((rp + i, qp + i) for i in range(ln))
            rp += ln; qp += ln
        elif op in (2, 3):   # D, N
            rp += ln
        elif op in (1, 4):   # I, S
            qp += ln
        elif op == 5:        # H
            pass
        else:
            return None
    return out


def alt_detail(bam, label):
    print(f"=== {label}: alt-read detail ===")
    cons = consensus_map(bam, POS0 - 300, POS0 + 300)
    alts = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            if aln.query_sequence[qp].upper() != ALT:
                continue
            qlen = aln.query_length
            cyc5 = (qp + 1) if not aln.is_reverse else (qlen - qp)
            pairs = aligned_pairs_norefbam(aln)
            mm = []
            if pairs is not None:
                for rp, qqp in pairs:
                    rb = cons.get(rp)
                    if not rb:
                        continue
                    maj, majn = rb.most_common(1)[0]
                    qb = aln.query_sequence[qqp].upper()
                    if qb != maj:
                        bq = aln.query_qualities[qqp] if aln.query_qualities else None
                        mm.append(dict(pos=rp + 1, consensus=maj, read=qb, bq=bq,
                                       dist_to_locus=(rp - POS0)))
            alts.append(dict(qname=aln.query_name, strand="-" if aln.is_reverse else "+",
                             start=int(aln.reference_start) + 1, end=int(aln.reference_end),
                             cigar=aln.cigarstring, bq=int(aln.query_qualities[qp]),
                             mapq=int(aln.mapping_quality), qlen=qlen,
                             end_dist=min(qp, qlen - 1 - qp),
                             cycle_from_5p_of_molecule=cyc5,
                             nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
                             n_mm_vs_consensus=len(mm),
                             nearby_mms=sorted([m for m in mm if abs(m["dist_to_locus"]) <= 60],
                                               key=lambda m: abs(m["dist_to_locus"]))[:20],
                             mate_pos=int(aln.next_reference_start) + 1,
                             proper=bool(aln.is_proper_pair)))
    for a in alts:
        print(json.dumps(a))
    return alts


def context(bam, label, flank=10, depth=300):
    print(f"=== {label}: minority bases at pos-{flank}..pos+{flank} ===")
    for col in bam.pileup(CHROM, POS0 - flank, POS0 + flank + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos + 1
        counts = defaultdict(Counter)
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            if aln.query_qualities and aln.query_qualities[qp] < 30:
                continue
            b = aln.query_sequence[qp].upper()
            counts[b]["-" if aln.is_reverse else "+"] += 1
        total = sum(sum(c.values()) for c in counts.values())
        parts = []
        for b, c in sorted(counts.items()):
            n = sum(c.values())
            if n > 0 and n < total * 0.9:
                parts.append(f"{b}:{n}({c.get('+',0)}f/{c.get('-',0)}r)")
        if parts:
            print(f"  pos {p}: total={total} minority -> {' '.join(parts)}")


def reverse_singleton_scan(bam, label, flank=150):
    """Scan a window: positions whose ONLY minority-alt support is on reverse
    strands with 1-3 reads (damage-like signature density in window)."""
    hit_positions = 0
    tot = 0
    for col in bam.pileup(CHROM, POS0 - flank, POS0 + flank + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        tot += 1
        counts = defaultdict(Counter)
        depths = 0
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            depths += 1
            counts[aln.query_sequence[qp].upper()]["-" if aln.is_reverse else "+"] += 1
        if depths < 20:
            continue
        for b, c in counts.items():
            n = sum(c.values())
            if 0 < n <= 3:
                hit_positions += 1
                print(f"  {label} singletonish pos {col.reference_pos + 1} {b} n={n} "
                      f"({c.get('+',0)}f/{c.get('-',0)}r) depth={depths}")
    print(f"  {label}: {hit_positions} of {tot} window positions have a 1-3-read minority allele")


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    a = alt_detail(bt, "TUMOR")
    a_n = alt_detail(bn, "NORMAL")
    context(bt, "TUMOR")
    context(bn, "NORMAL")
    reverse_singleton_scan(bt, "TUMOR")
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0334/custom_view.json", "w") as fh:
        json.dump(dict(tumor_alt_detail=a, normal_alt_detail=a_n), fh, indent=2)
    bt.close(); bn.close()

if __name__ == "__main__":
    main()