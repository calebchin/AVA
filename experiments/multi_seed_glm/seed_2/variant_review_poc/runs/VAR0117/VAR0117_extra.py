#!/usr/bin/env python3
"""Extra read-level features for VAR0117 chr12:96869818 C>G, derived with bam_access.
Adds: alt-read full mismatch/end-mismatch localization (is the alt base the ONLY
mismatch, and are extra mismatches clustered near ends), mate-pair corroboration
(does the mate of each alt-supporting read also show the alt at its corresponding
position), forward-strand ref-read end-distance baseline, and neighboring-base
qual context around the alt base."""
import sys, json, statistics as st
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM, POS1, REF, ALT = "chr12", 96869818, "C", "G"
POS0 = POS1 - 1


def read_block(bam, chrom, pos0):
    out = []
    for r in bam.fetch(chrom, pos0 - 1, pos0 + 2):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        out.append(r)
    return out


def base_at(r, pos0):
    """ Return (base, qual) that read r shows at ref pos0, else (None, None). """
    for qpos, rpos in r.get_aligned_pairs(matches_only=True):
        if rpos == pos0:
            b = r.query_sequence[qpos] if r.query_sequence else None
            q = (r.query_qualities[qpos] if r.query_qualities is not None else None)
            return b, q
    return None, None


def mismatches_of(r):
    """ list of (ref_pos0, ref_base, read_base, qual) mismatches, incl. near ends. """
    mm = []
    try:
        NM = r.get_tag("NM")
    except KeyError:
        NM = None
    for qpos, rpos in r.get_aligned_pairs(matches_only=True):
        if r.query_sequence is None or rpos is None:
            continue
        b = r.query_sequence[qpos]
        q = r.query_qualities[qpos] if r.query_qualities is not None else None
        refb = CHROM_ref.get(rpos) if CHROM_ref else None
        if b.upper() and refb and b.upper() != refb.upper():
            mm.append((rpos + 1, refb, b.upper(), q))
    return mm, NM


# build small reference of the aligned reads' region via MD? Simpler: use pysam's
# get_aligned_pairs with a reference fasta is unavailable; instead the ref base at
# the locus is known, and for other positions use bam.pileup? Use read.query_sequence
# vs consensus: approximate ref base = majority base among all reads at that position.
def consensus_reference(bam, chrom, center0, span=400):
    ref = {}
    for col in bam.pileup(chrom, center0 - span, center0 + span, truncate=True,
                          stepper="samtools", min_base_quality=0):
        if col.reference_pos < center0 - span:
            continue
        bases = {}
        for pr in col.pileups:
            if pr.is_del or pr.is_refskip or pr.alignment.is_unmapped \
               or pr.alignment.is_secondary or pr.alignment.is_supplementary:
                continue
            b = pr.alignment.query_sequence[pr.query_position]
            bases[b.upper()] = bases.get(b.upper(), 0) + 1
        if bases:
            ref[col.reference_pos] = max(bases, key=bases.get)
    return ref


def main():
    global CHROM_ref
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    CHROM_ref = consensus_reference(bt, CHROM, POS0)

    report = {"locus": f"{CHROM}:{POS1} {REF}>{ALT}"}

    # ---- per-read audit of all reads carrying the alt in TUMOR/NORMAL ----
    report["tumor_alt_reads"] = []
    for label, bam, want in (("tumor", bt, ALT), ("normal", bn, ALT)):
        for r in read_block(bam, CHROM, POS0):
            b, q = base_at(r, POS0)
            if b is None or b.upper() != want:
                continue
            mm, NM = mismatches_of(r)
            qstart = r.query_alignment_start
            qend = r.query_alignment_end
            other_mm = [m for m in mm if m[0] != POS1]
            # distance of each extra mismatch from nearest query-alignment end
            extra_near_end = 0
            for m in other_mm:
                qpos_of = None
                for qp, rp in r.get_aligned_pairs(matches_only=True):
                    if rp == m[0] - 1:
                        qpos_of = qp
                        break
                if qpos_of is not None and (qpos_of < qstart + 15 or qpos_of > qend - 15):
                    extra_near_end += 1
            mate_b, mate_q = None, None
            if r.next_reference_start and not r.mate_is_unmapped:
                try:
                    for mr in bam.fetch(CHROM, r.next_reference_start, r.next_reference_start + 2):
                        if mr.query_name == r.query_name and mr.is_read2 != r.is_read2:
                            mate_b, mate_q = base_at(mr, POS0)
                            break
                except (ValueError, OverflowError):
                    pass
            entry = {
                "qname": r.query_name,
                "flag_strand": "-" if r.is_reverse else "+",
                "start1": r.reference_start + 1,
                "end1": r.reference_end if r.reference_end else None,
                "mapq": r.mapping_quality,
                "bq_alt_base": q,
                "cigar": r.cigarstring,
                "nm_tag": NM,
                "n_mismatch_positions_from_pairs": len(mm),
                "alt_base_is_only_mismatch": (len(mm) == 1),
                "extra_mismatches": [{"pos": m[0], "ref": m[1], "alt": m[2], "bq": m[3]} for m in other_mm],
                "extra_mm_near_end15": extra_near_end,
                "mate_shows_alt": None if mate_b is None else (mate_b.upper() == want),
                "mate_base": mate_b,
            }
            report.setdefault(f"{label}_alt_reads", []).append(entry)

    # ---- forward-strand ref-read baseline: end distances of F-strand ref reads ----
    fwd_ref_enddist, all_mm_dist = [], []
    for r in read_block(bt, CHROM, POS0):
        b, q = base_at(r, POS0)
        if b is None:
            continue
        if b.upper() == REF and not r.is_reverse:
            d = min(r.get_aligned_pairs(matches_only=True)[0][1] and
                    (POS0 - r.reference_start), r.reference_end - POS0 - 1) if False else \
                min(POS0 - r.reference_start, r.reference_end - POS0 - 1)
            fwd_ref_enddist.append(d)
    report["tumor_fwd_ref_enddist_to_site"] = sorted(fwd_ref_enddist)
    report["tumor_fwd_ref_within10_of_end"] = sum(1 for d in fwd_ref_enddist if d < 10)

    # ---- forward-strand mismatch (C>G or any-C/G) burden on F-strand ref reads ----
    cg_on_fwd = 0
    for r in read_block(bt, CHROM, POS0):
        b, _ = base_at(r, POS0)
        if b is None:
            continue
        if b.upper() == "G" and not r.is_reverse:
            cg_on_fwd += 1
    report["tumor_G_on_fwd_strand_total"] = cg_on_fwd

    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0117/extra_features.json", "w") as f:
        json.dump(report, f, indent=2)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()