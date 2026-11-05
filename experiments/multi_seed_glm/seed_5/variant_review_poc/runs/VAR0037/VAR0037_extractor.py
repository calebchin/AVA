#!/usr/bin/env python
"""VAR0037 custom extractor -- copied from the shared extract_pileup_features.py.

Changes vs the shared script (read-level context checks, same alignment access via
bam_access):
  1. NEW neighborhood scan: for every position within +/-FLANK bp of the candidate,
     tally the base counts (BQ>=25 primary reads) in tumor and normal. Reports the
     consensus base and the count/BQ of the minority allele, so we can see whether
     the alt-supporting reads carry a shared nearby mismatch (misalignment/haplotype
     artifact signature) and whether the candidate sits next to sequencing errors.
  2. NEW mismatch-co-occurrence: for the 9 tumor alt reads, list the query offsets
     and bam positions of ALL mismatches vs the local consensus, to see if a second
     mismatch recurs across alt reads at one place.
  3. Same per-site pileup feature block as the original (unchanged definitions),
     re-emitted so this file is a self-contained evidence record.
"""
import argparse, json, os, sys, statistics as st, collections
import pysam
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

FLANK = 100
MIN_BQ = 25


def site_counts(bam, chrom, p0, p1):
    """per-reference-position base tallies for primary, non-QCfail reads, BQ>=MIN_BQ."""
    out = collections.defaultdict(collections.Counter)
    indels = collections.defaultdict(collections.Counter)
    for col in bam.pileup(chrom, p0, p1, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=True):
        rp = col.reference_pos
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None or aln.query_qualities is None:
                continue
            bq = int(aln.query_qualities[qpos])
            if bq < MIN_BQ:
                continue
            out[rp][aln.query_sequence[qpos].upper()] += 1
            # indels anchored at this position (adjacent ops in CIGAR)
            if aln.cigartuples:
                # find query offset index mapping; simpler: check next op from qpos via reference position scan
                pass
    return out


def indel_counts(bam, chrom, p0, p1):
    out = collections.defaultdict(collections.Counter)
    for col in bam.pileup(chrom, p0, p1, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=10, ignore_overlaps=True):
        rp = col.reference_pos
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            for ind in pr.indels if hasattr(pr, "indels") else []:
                pass
        # pysam pileupcolumn has .indels? not directly; skip -- mismatches are the focus
    return out


def summarize(counter_pos, pos0, pos1, ref_base_at):
    rows = []
    for rp in range(pos0, pos1):
        c = counter_pos.get(rp)
        if not c:
            continue
        total = sum(c.values())
        base, k = c.most_common(1)[0]
        rec = dict(pos=rp + 1, depth_bq25=total, consensus=base)
        minority = {b: n for b, n in c.items() if b != base}
        if minority:
            rec["minority"] = minority
        rows.append(rec)
    return rows


def alt_read_mismatches(bam, chrom, pos1, ref, alt, alt_starts):
    """For reads supporting the alt: report other non-consensus bases across +/-FLANK."""
    pos0 = pos1 - 1
    lo, hi = pos0 - FLANK, pos0 + FLANK
    counts = site_counts(bam, chrom, lo, hi)
    consensus = {rp: c.most_common(1)[0][0] for rp, c in counts.items() if c}
    res = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if int(aln.reference_start) not in alt_starts:
                continue
            if aln.is_secondary or aln.is_supplementary:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            mm = []
            for offset in range(0, aln.query_length or 0):
                rpos = aln.reference_start + offset
                if aln.cigartuples:
                    pass
            # use get_aligned_pairs for correctness (handles indels)
            for qp,(rp) in aln.get_aligned_pairs(matches_only=True):
                if rp is None or qp is None: continue
                if not (lo <= rp < hi): continue
                b = aln.query_sequence[qp].upper()
                cb = consensus.get(rp)
                bq = int(aln.query_qualities[qp]) if aln.query_qualities else None
                if cb and b != cb:
                    mm.append(dict(pos=rp+1, base=b, consensus=cb, bq=bq))
            res.append(dict(ref_start=int(aln.reference_start), reverse=aln.is_reverse,
                            n_mismatch=len(mm),
                            mismatches=[m for m in mm if m["pos"] != pos1]))
    return res


def profile_sample(bam, chrom, pos1, ref, alt):
    pos0 = pos1 - 1
    ref = ref.upper(); alt = alt.upper()
    reads = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = bq = end_dist = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    bq = int(aln.query_qualities[qpos])
                qlen = aln.query_length or len(aln.query_sequence)
                end_dist = min(qpos, qlen - 1 - qpos)
            reads.append(dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                              is_rev=bool(aln.is_reverse), end_dist=end_dist,
                              is_dup=bool(aln.is_duplicate),
                              is_secondary=bool(aln.is_secondary), is_supp=bool(aln.is_supplementary),
                              is_qcfail=bool(aln.is_qcfail), ref_start=int(aln.reference_start),
                              del_or_skip=(qpos is None)))
    prim = [r for r in reads if not (r["is_secondary"] or r["is_supp"] or r["is_dup"] or r["is_qcfail"] or r["del_or_skip"])]
    n_ref = sum(1 for r in prim if r["base"] == ref)
    n_alt = sum(1 for r in prim if r["base"] == alt)
    return dict(primary_depth=len(prim), ref_count=n_ref, alt_count=n_alt,
                vaf=round(n_alt/max(n_ref+n_alt,1),4))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()
    pos0 = a.pos - 1
    lo, hi = pos0 - FLANK, pos0 + FLANK

    report = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}", flank=FLANK, min_bq=MIN_BQ)

    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()

    counts_t = site_counts(bt, a.chrom, lo, hi)
    counts_n = site_counts(bn, a.chrom, lo, hi)

    # consensus from combined (both samples) to define reference proxy
    comb = collections.defaultdict(collections.Counter)
    for d in (counts_t, counts_n):
        for rp, c in d.items():
            comb[rp].update(c)
    consensus = {rp: c.most_common(1)[0][0] for rp, c in comb.items() if c}

    def flank_rows(counts):
        rows = []
        for rp in range(lo, hi):
            c = counts.get(rp)
            if not c:
                continue
            total = sum(c.values())
            minority = {b: n for b, n in c.items() if b != consensus.get(rp)}
            if minority and max(minority.values()) >= 3:
                rows.append(dict(pos=rp+1, consensus=consensus.get(rp), depth=total,
                                 minority=minority))
        return rows

    report["flanking_minority_sites_tumor"] = flank_rows(counts_t)
    report["flanking_minority_sites_normal"] = flank_rows(counts_n)

    # alt-read mismatch profile in tumor
    alt_starts = set()
    for col in bt.pileup(a.chrom, pos0, pos0+1, truncate=True, stepper="nofilter",
                         max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None: continue
            if (not aln.is_secondary and not aln.is_supplementary and not aln.is_duplicate
                    and not aln.is_qcfail and aln.query_sequence[qpos].upper() == a.alt.upper()):
                alt_starts.add(int(aln.reference_start))
    report["alt_starts"] = sorted(alt_starts)
    report["alt_read_mismatches_tumor"] = alt_read_mismatches(bt, a.chrom, a.pos, a.ref, a.alt, alt_starts)

    report["tumor_site"] = profile_sample(bt, a.chrom, a.pos, a.ref, a.alt)
    report["normal_site"] = profile_sample(bn, a.chrom, a.pos, a.ref, a.alt)

    # consensus base at the candidate itself, sanity
    report["consensus_at_variant"] = consensus.get(pos0)

    bt.close(); bn.close()
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)
    print(json.dumps({k: report[k] for k in
        ["tumor_site","normal_site","consensus_at_variant","alt_starts",
         "flanking_minority_sites_tumor","flanking_minority_sites_normal"]}, indent=2)[:4000])
    print("--- alt-read mismatches (non-variant) ---")
    for r in report["alt_read_mismatches_tumor"]:
        print(r["ref_start"], "rev" if r["reverse"] else "fwd", "n_mm_offvariant=", r["n_mismatch"]-1, r["mismatches"])

if __name__ == "__main__":
    main()