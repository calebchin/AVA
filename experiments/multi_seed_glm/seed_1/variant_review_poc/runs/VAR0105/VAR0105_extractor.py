#!/usr/bin/env python
"""VAR0105 modified extractor: adds read-level features beyond the shared script.

Changes vs the shared extractor (documented per instructions):
  * Reference sequence proxy: per-column consensus derived from the NORMAL pileup
    over a +/-30bp window (only columns with >=5 primary reads of BQ>=20 kept),
    so per-read mismatch profiles can be computed without a reference FASTA.
  * Per-read WINDOW mismatch counts in the TUMOR (alt reads vs ref reads),
    split into: near the variant (<=5bp), local (<=15bp), whole window; plus
    mismatch distance list -- these probe misalignment/local-artifact signatures.
  * Nearby-indel scan: reads carrying a D or I CIGAR op within +/-5bp of locus.
  * Fragment/overlap audit for alt reads: distinct query names, mate reference
    start/end, mate overlap of the locus and mate's base there.
  * Background read-end-distance distribution of all primary tumor reads at the
    locus, to judge whether alt read end-distances are unusual.
  * Local consensus context (+/-3bp) around the variant for motif sanity.
Only the two alignment files (bam_access) are opened; no other input.
"""
import json, os, sys, statistics as st, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF_BASE, ALT_BASE = "chr5", 65909012, "A", "T"
POS0 = POS1 - 1
WIN = 30           # +/- bp window for consensus / mismatch profiling
MIN_CONS = 5       # min supporting reads for a consensus column
EVID = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0105/evidence.json"


def agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def is_primary(aln):
    return not (aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail)


def softclip(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def collect_reads(bam, lo0, hi0_excl):
    """All primary, non-skip reads overlapping [lo0, hi0_excl)."""
    reads = []
    for aln in bam.fetch(CHROM, lo0, hi0_excl):
        if not is_primary(aln):
            continue
        ref_pos, qs = [], []
        if aln.query_sequence is None:
            continue
        seq, qual = aln.query_sequence.upper(), aln.query_qualities
        cig = aln.cigartuples or []
        rpos = aln.reference_start
        qpos = 0
        has_indel_near = False
        for op, l in cig:
            if op in (0, 7, 8):            # M/=/X
                for i in range(l):
                    rp, qp = rpos + i, qpos + i
                    if lo0 <= rp < hi0_excl:
                        ref_pos.append(rp)
                        qs.append((seq[qp], int(qual[qp]) if qual is not None else 0))
                rpos += l; qpos += l
            elif op == 1:                   # I
                if lo0 <= rpos <= POS0 + 5 and rpos >= POS0 - 5:
                    has_indel_near = True
                qpos += l
            elif op == 2 or op == 3:        # D / N
                for i in range(l):
                    rp = rpos + i
                    if lo0 <= rp <= POS0 + 5 and rp >= POS0 - 5:
                        has_indel_near = True
                rpos += l
            elif op == 4:                   # S
                qpos += l
            elif op == 5 or op == 6:        # H / P -- consume neither
                pass
            else:
                break
        if not ref_pos:
            continue
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            nm = None
        reads.append(dict(
            qname=aln.query_name, bases=dict(zip(ref_pos, [b for b, _ in qs])), quals=dict(zip(ref_pos, [q for _, q in qs])),
            is_rev=aln.is_reverse, mapq=int(aln.mapping_quality),
            nm=nm, softclip=softclip(aln), indel_near=has_indel_near,
            ref_start=int(aln.reference_start),
            mate_start=int(aln.next_reference_start) if aln.next_reference_start >= 0 else None,
            mate_unmapped=aln.mate_is_unmapped,
            is_proper=aln.is_proper_pair))
    return reads


def build_consensus(reads):
    """Per-column modal base from reads with baseq>=20."""
    cons = {}
    cols = sorted({c for r in reads for c in r["bases"]})
    for c in cols:
        votes = [r["bases"][c] for r in reads
                 if c in r["bases"] and r["quals"][c] >= 20]
        if len(votes) >= MIN_CONS:
            cons[c] = collections.Counter(votes).most_common(1)[0][0]
    return cons


def window_mismatch_profile(reads, cons):
    """For each read: mismatch counts vs consensus inside the window."""
    for r in reads:
        mism_all, mism_var5, mism_local, dists = [], [], [], []
        var_seen = None
        for c, b in r["bases"].items():
            if c not in cons:
                continue
            if b != cons[c]:
                d = c - POS0
                mism_all.append(abs(d))
                if abs(d) <= 5:
                    mism_var5.append(abs(d))
                if abs(d) <= 15:
                    mism_local.append(abs(d))
                dists.append(d)
                if d == 0:
                    var_seen = b
        r["wm_all"] = len(mism_all)          # whole +/-30 window
        r["wm_var5"] = len(mism_var5)        # within +-5 of variant
        r["wm_local"] = len(mism_local)      # within +-15
        r["mismatch_dists"] = sorted(dists)
        r["base_at_variant"] = var_seen
    return reads


def main():
    lo0, hi0_excl = POS0 - WIN, POS0 + WIN + 1

    bt = bam_access.open_tumor()
    tn = collect_reads(bt, lo0, hi0_excl)
    bt.close()
    bn = bam_access.open_normal()
    nn = collect_reads(bn, lo0, hi0_excl)
    bn.close()

    cons = build_consensus(nn)              # reference proxy from NORMAL
    cons_str = "".join(cons.get(c, "?") for c in range(min(cons), max(cons) + 1)) if cons else ""
    window_mismatch_profile(tn, cons)
    window_mismatch_profile(nn, cons)

    at_site = [r for r in tn if POS0 in r["bases"]]
    ref_r = [r for r in at_site if r["bases"][POS0] == REF_BASE]
    alt_r = [r for r in at_site if r["bases"][POS0] == ALT_BASE]
    norm_at_site = [r for r in nn if POS0 in r["bases"]]

    end_bg = []
    # background end-distance: distance of the read's further coverage edge from locus
    bg_enddist = [min(POS0 - r["ref_start"], max(r["bases"]) - POS0) for r in at_site]

    bg = dict(
        n_primary_reads_at_site=len(at_site),
        end_dist_to_further_covered_side=agg(bg_enddist),
        frac_end_lt10=round(sum(1 for d in bg_enddist if d < 10) / len(at_site), 3) if at_site else None,
        frac_end_lt20=round(sum(1 for d in bg_enddist if d < 20) / len(at_site), 3) if at_site else None,
        frac_end_lt30=round(sum(1 for d in bg_enddist if d < 30) / len(at_site), 3) if at_site else None,
        ref_nm=agg([r["nm"] for r in ref_r]),
        ref_window_mismatch_all=agg([r["wm_all"] for r in ref_r]),
        ref_window_mismatch_local=agg([r["wm_local"] for r in ref_r]),
        ref_window_mismatch_var5=agg([r["wm_var5"] for r in ref_r]),
    )

    alt_detail = [
        dict(qname=r["qname"][:6] + "...", strand=("-" if r["is_rev"] else "+"),
             base_at_variant=r["base_at_variant"],
             bq=r["quals"][POS0], mapq=r["mapq"], nm=r["nm"], softclip=r["softclip"],
             indel_within_5bp=r["indel_near"],
             wm_all=r["wm_all"], wm_local=r["wm_local"], wm_var5=r["wm_var5"],
             mismatch_offsets=r["mismatch_dists"],
             ref_start=r["ref_start"], mate_start=r["mate_start"],
             mate_unmapped=r["mate_unmapped"], proper_pair=r["is_proper"])
        for r in alt_r]

    mate_overlap = 0
    for r in alt_r:
        if r["mate_start"] is None:
            continue
        # fragment overlap of the locus by mate (approx: read len ~ 148/101 unknown,
        # so use whether mate start lies within read span)
        if r["ref_start"] <= r["mate_start"] <= max(r["bases"]):
            mate_overlap += 1

    derived = dict(
        window_bp=WIN, consensus_source="normal pileup, BQ>=20, min 5 reads",
        consensus_context_pm3="".join(cons.get(POS0 + d, "?") for d in range(-3, 4)),
        consensus_present=sorted({c - POS0 for c in cons}).count(0) == 1,
        missing_consensus_offsets_pm30=[c - POS0 for c in range(lo0, hi0_excl) if c not in cons],
        counts=dict(tumor_reads_at_site=len(at_site), tumor_ref=len(ref_r),
                    tumor_alt=len(alt_r), normal_reads_at_site=len(norm_at_site),
                    normal_alt=sum(1 for r in norm_at_site if r["bases"].get(POS0) == ALT_BASE)),
        background=bg,
        alt_read_detail=alt_detail,
        alt_mate_overlap_count=mate_overlap,
        alt_distinct_query_names=len({r["qname"] for r in alt_r}),
        indel_near_variant_reads=dict(
            tumor=sum(1 for r in at_site if r["indel_near"]),
            normal=sum(1 for r in nn if r["indel_near"])),
        normal_ref_nm=agg([r["nm"] for r in norm_at_site if r["bases"].get(POS0) == REF_BASE]),
    )

    with open(EVID) as fh:
        evid = json.load(fh)
    evid["derived"] = derived
    with open(EVID, "w") as fh:
        json.dump(evid, fh, indent=2)

    print(json.dumps(derived, indent=2))


if __name__ == "__main__":
    main()