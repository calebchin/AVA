#!/usr/bin/env python
"""Custom read-level view for VAR0323 (my copy/work, not the shared script).

Adds: (a) full per-read detail for the ALT reads and the 'other'-base read,
(b) NM distribution of REF reads for comparison, (c) co-mismatch analysis --
whether the alt reads share additional mismatches elsewhere (neighboring-error
artifact signature), using the depth-consensus of the pileup as reference
(no fasta available), (d) whether ref reads with NM>=2 exist.
"""
import os, sys, json, collections, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS, REF, ALT = "chr11", 64774081, "A", "T"
POS0 = POS - 1
WIN = 200


def consensus(bam):
    """depth-consensus base per column in window; also per-column depth."""
    cons = {}
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        bases = collections.Counter()
        for pr in col.pileups:
            qpos = pr.query_position
            if qpos is None or pr.alignment.is_secondary or pr.alignment.is_supplementary \
               or pr.alignment.is_duplicate:
                continue
            bases[pr.alignment.query_sequence[qpos].upper()] += 1
        if bases:
            cons[col.reference_pos] = bases.most_common(1)[0][0]
    return cons


def fetch(bam):
    prs = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        prs.extend(col.pileups)
    return prs


def mm_vs_consensus(aln, cons):
    out = []
    for qpos, rpos in aln.get_aligned_pairs():
        if rpos is None or qpos is None:
            continue
        if rpos not in cons:
            continue
        q = aln.query_sequence[qpos].upper()
        if q != cons[rpos]:
            out.append((rpos + 1, cons[rpos], q, int(aln.query_qualities[qpos]),
                        rpos + 1 == POS))
    return out


def main():
    res = {}
    for sample, bam in (("tumor", bam_access.open_tumor()),
                        ("normal", bam_access.open_normal())):
        cons = consensus(bam)
        alt_rows, oth_rows, ref_nm, ref_bq, ref_mism = [], [], [], [], []
        for pr in fetch(bam):
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None:
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos])
            flagged = (aln.is_duplicate or aln.is_secondary or aln.is_supplementary
                       or aln.is_qcfail)
            if flagged:
                continue
            if base == ALT:
                mm = mm_vs_consensus(aln, cons)
                qlen = len(aln.query_sequence)
                alt_rows.append(dict(
                    read=aln.query_name, strand=("-" if aln.is_reverse else "+"),
                    ref_start=aln.reference_start + 1, cigar=aln.cigarstring,
                    mapq=aln.mapping_quality, bq=bq, qpos_at_site=qpos, qlen=qlen,
                    end_dist=min(qpos, qlen - 1 - qpos), nm=int(aln.get_tag("NM")),
                    mismatches=mm,
                ))
            elif base == REF:
                try:
                    nm = int(aln.get_tag("NM"))
                except KeyError:
                    nm = None
                ref_nm.append(nm)
                ref_bq.append(bq)
                ref_mism.append(len(mm_vs_consensus(aln, cons)))
            else:
                oth_rows.append(dict(base=base, bq=bq, mapq=aln.mapping_quality,
                                     strand=("-" if aln.is_reverse else "+"),
                                     nm=(int(aln.get_tag("NM")) if aln.has_tag("NM") else None),
                                     mismatches=mm_vs_consensus(aln, cons)))
        ref_nm_nonnull = [x for x in ref_nm if x is not None]
        ref_mism = [x for x in ref_mism]
        res[sample] = dict(
            alt_reads=alt_rows, other_base_reads=oth_rows,
            ref_nm=dict(n=len(ref_nm_nonnull),
                        mean=round(st.mean(ref_nm_nonnull), 2) if ref_nm_nonnull else None,
                        median=st.median(ref_nm_nonnull) if ref_nm_nonnull else None,
                        frac_nm_ge2=round(sum(1 for x in ref_nm_nonnull if x >= 2)
                                          / len(ref_nm_nonnull), 3) if ref_nm_nonnull else None,
                        frac_nm_ge3=round(sum(1 for x in ref_nm_nonnull if x >= 3)
                                          / len(ref_nm_nonnull), 3) if ref_nm_nonnull else None),
            ref_mism_vs_cons=dict(n=len(ref_mism), mean=round(st.mean(ref_mism), 2) if ref_mism else None,
                                  frac_ge2=round(sum(1 for x in ref_mism if x >= 2) / len(ref_mism), 3) if ref_mism else None),
            ref_bq=dict(n=len(ref_bq), mean=round(st.mean(ref_bq), 2) if ref_bq else None),
            consensus_at_site=cons.get(POS0),
        )
        bam.close()
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "custom_view.json")
    with open(out_path, "w") as fh:
        json.dump(res, fh, indent=2, default=int)
    print(json.dumps(res, indent=2, default=int))


if __name__ == "__main__":
    main()