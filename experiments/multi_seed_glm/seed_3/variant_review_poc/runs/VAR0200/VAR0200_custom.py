"""Custom read-level view for VAR0200 chr1:159049177 T>C (blind adjudication).

Added relative to the shared extractor:
  - full per-read pileup detail at the site for both samples (all reads, both alleles),
    incl. read position of the locus within the read, mate/fragment info, CIGAR,
    mismatches seen in the read around the locus (5bp window).
  - neighborhood scan: any other positions within +/-60bp where the same reads' bases
    disagree with the reference (context of localized misalignment).
  - reads overlapping the region on each strand: how many cover, alt counts per strand.
"""
import sys, os
from collections import Counter, defaultdict

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr1", 159049177, "T", "C"
P0 = POS - 1  # 0-based


def detailed(sample_name, af):
    print(f"===== {sample_name} =====")
    coverage = {"fwd": Counter(), "rev": Counter()}
    for pileupcol in af.pileup(CHROM, P0 - 60, P0 + 60, truncate=False, stepper="samtools",
                               min_base_quality=0, ignore_overlaps=False):
        rp = pileupcol.reference_pos
        for pr in pileupcol.pileups:
            if pr.is_del or pr.is_refskip:
                continue
            aln = pr.alignment
            strand = "fwd" if not aln.is_reverse else "rev"
            coverage[strand][rp] += 1
            if rp != P0:
                continue
            base = pr.alignment.query_sequence[pr.query_position]
            q = pr.alignment.query_qualities[pr.query_position]
            qlen = aln.query_length
            # position of the locus inside the read (0-based) and distance to each end
            read_pos = pr.query_position if not aln.is_reverse else qlen - 1 - pr.query_position
            end_dist_left = read_pos
            end_dist_right = qlen - 1 - read_pos
            # count mismatches vs reference in a +/-5bp window of the read alignment
            mism = []
            forqp = aln.get_aligned_pairs(with_seq=True)
            for qp, rp2, refb in forqp:
                if qp is None or rp2 is None:
                    continue
                if abs(rp2 - P0) <= 5:
                    rb = aln.query_sequence[qp]
                    if rb.upper() != refb.upper():
                        mism.append(f"{refb}>{rb}(Q{aln.query_qualities[qp]})")
            print(f"  {base} Q{q} strand={strand} MAPQ={aln.mapping_quality} "
                  f"readpos={read_pos}/{qlen} endL={end_dist_left} endR={end_dist_right} "
                  f"NM={aln.get_tag('NM') if aln.has_tag('NM') else '?'} "
                  f"start={aln.reference_start} dup={aln.is_duplicate} "
                  f"mateRev={(aln.flag & 32) != 0} "
                  f"mism5bp={','.join(mism) if mism else '-'}")
    lo = P0 - 60
    print(f"  coverage per strand: fwd_alt={coverage['fwd'][P0] if False else ''}", end="")
    return coverage


def alt_per_strand(sample_name, af):
    counts = {"fwd_ref": 0, "fwd_alt": 0, "rev_ref": 0, "rev_alt": 0, "other": 0}
    for pileupcol in af.pileup(CHROM, P0, P0 + 1, truncate=True, stepper="samtools",
                               min_base_quality=0, ignore_overlaps=False):
        for pr in pileupcol.pileups:
            if pr.is_del or pr.is_refskip or pr.query_position is None:
                continue
            aln = pr.alignment
            base = aln.query_sequence[pr.query_position].upper()
            strand = "fwd" if not aln.is_reverse else "rev"
            if base == REF:
                counts[f"{strand}_ref"] += 1
            elif base == ALT:
                counts[f"{strand}_alt"] += 1
            else:
                counts["other"] += 1
    print(f"{sample_name} strand counts: {counts}")


def neighborhood_mismatch(sample_name, af):
    """Positions within +/-60bp where >20% of covering reads disagree with reference."""
    hits = []
    for pileupcol in af.pileup(CHROM, P0 - 60, P0 + 60, truncate=False, stepper="samtools",
                               min_base_quality=0, ignore_overlaps=False):
        rp = pileupcol.reference_pos
        c = Counter()
        for pr in pileupcol.pileups:
            if pr.is_del or pr.is_refskip or pr.query_position is None:
                continue
            c[pr.alignment.query_sequence[pr.query_position].upper()] += 1
        tot = sum(c.values())
        if tot < 5:
            continue
        for b, n in c.items():
            if n / tot > 0.2 and not (rp == P0 and b == ALT):
                hits.append((rp, b, n, tot))
    if hits:
        print(f"{sample_name} other >20%-minor-allele positions nearby: {hits}")
    else:
        print(f"{sample_name} no other high-minor-allele positions within +/-60bp")


t = open_tumor()
n = open_normal()
alt_per_strand("TUMOR", t)
alt_per_strand("NORMAL", n)
print()
detailed("TUMOR", t)
detailed("NORMAL", n)
print()
neighborhood_mismatch("TUMOR", t)
neighborhood_mismatch("NORMAL", n)
t.close(); n.close()