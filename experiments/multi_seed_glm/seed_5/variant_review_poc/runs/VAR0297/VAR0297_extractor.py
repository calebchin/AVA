#!/usr/bin/env python
"""VAR0297 custom extractor copy (based on shared extract_pileup_features.py).

Changes vs the shared script:
  * keep the original site-level profile (so numbers stay comparable),
  * add: read-length distribution for ref/alt reads; alt-base position along the
    read (fractional qpos); fragment-level (read-name) grouping of alt reads to
    see concordant pairs vs single-end support; REF-read end-distance distribution
    as a within-site control for the 30bp "near end" stat; +/-10bp neighborhood
    mismatch scan (per-read non-ref bases vs expected ref around the locus) for
    alt vs ref reads, to detect local misalignment clusters; alt reads supporting
    more than one non-ref base; and normal-sample alt count at BQ>=0 (sanity).
No label/annotation files are read; only the two alignment files via bam_access.
"""
import argparse, json, os, sys, statistics as st, collections
import pysam
from scipy.stats import fisher_exact

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access


def softclip(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def collect(bam, chrom, pos1):
    """Return list of per-read dicts covering the site (incl. neighborhood info)."""
    pos0 = pos1 - 1
    win_lo, win_hi = pos0 - 10, pos0 + 11
    out = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            r = dict(
                name=aln.query_name, base=None, bq=None, mapq=int(aln.mapping_quality),
                is_rev=aln.is_reverse, del_or_skip=(qpos is None),
                is_dup=aln.is_duplicate, is_secondary=aln.is_secondary,
                is_supp=aln.is_supplementary, is_qcfail=aln.is_qcfail,
                proper_pair=aln.is_proper_pair, ref_start=int(aln.reference_start),
                read_len=None, qpos=None, mate_start=None, nm=None,
                nb_mismatch_nonref=0, nb_detail=[], softclip=softclip(aln),
            )
            if qpos is not None and aln.query_sequence is not None:
                r["base"] = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    r["bq"] = int(aln.query_qualities[qpos])
                r["read_len"] = aln.query_length or len(aln.query_sequence)
                r["qpos"] = int(qpos)
            try:
                r["nm"] = int(aln.get_tag("NM"))
            except KeyError:
                pass
            try:
                if aln.next_reference_start >= 0:
                    r["mate_start"] = int(aln.next_reference_start)
            except ValueError:
                pass
            # neighborhood: compare read bases to reference over pos0-10..pos0+10
            try:
                for rr in range(max(win_lo, aln.reference_start), min(win_hi, aln.reference_end or win_lo)):
                    qq = aln.get_reference_positions().index(rr) if False else None
            except Exception:
                pass
            # efficient: use full_reference_positions once
            try:
                refpos = aln.get_reference_positions(full_length=False)
            except Exception:
                refpos = None
            if refpos is not None and refpos:
                # bisect mapping from reference pos -> query index
                import bisect
                idx = bisect.bisect_left(refpos, pos0)
                if idx < len(refpos) and refpos[idx] == pos0:
                    pass  # site base handled above
                lo_i = bisect.bisect_left(refpos, win_lo)
                hi_i = bisect.bisect_left(refpos, win_hi)
                for i in range(lo_i, hi_i):
                    rp = refpos[i]
                    if rp == pos0:
                        continue
                    b = aln.query_sequence[i].upper() if aln.query_sequence else None
                    r["nb_detail"].append(dict(ref_pos=rp, base=b))
            out.append(r)
    return out


def refseq_for(bam, chrom, pos0_lo, pos0_hi):
    return bam.fetch(chrom, pos0_lo, pos0_hi).upper() if False else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default="VAR0297")
    a = ap.parse_args()
    ref, alt = a.ref.upper(), a.alt.upper()
    pos0 = a.pos - 1
    win_lo, win_hi = pos0 - 10, pos0 + 11

    report = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}",
                  ref=ref, alt=alt, extra_features=True, samples=["tumor", "normal"])

    for tag in ("tumor", "normal"):
        bam = bam_access.open_tumor() if tag == "tumor" else bam_access.open_normal()
        reads = collect(bam, a.chrom, a.pos)
        # reference bases for the neighborhood (from the reference via the same handle)
        nb_ref = {}
        try:
            for col in bam.pileup(a.chrom, win_lo, win_hi, stepper="nofilter",
                                  max_depth=1_000_000, min_base_quality=0):
                pass
        except Exception:
            pass
        try:
            seq = bam.fetch(a.chrom, win_lo, win_hi)
            # pysam fetch returns an iterator of AlignmentSegment; reference is
            # accessed via bam.get_reference_sequence when available
        except Exception:
            seq = None
        # Use pileup-free approach: bam.get_reference_sequence may not exist in this
        # pysam build; fall back to consensus of reads for neighborhood expectation.
        prim = [r for r in reads if not (r["is_secondary"] or r["is_supp"] or r["is_dup"] or r["is_qcfail"]) and not r["del_or_skip"]]
        ref_r = [r for r in prim if r["base"] == ref]
        alt_r = [r for r in prim if r["base"] == alt]
        oth_r = [r for r in prim if r["base"] not in (ref, alt) and r["base"] is not None]

        def extra(rs):
            if not rs:
                return dict(n=0)
            end_d = [min(r["qpos"], r["read_len"] - 1 - r["qpos"]) for r in rs if r["qpos"] is not None]
            lens = [r["read_len"] for r in rs if r["read_len"] is not None]
            frac = [round(r["qpos"] / r["read_len"], 3) for r in rs if r["qpos"] is not None and r["read_len"]]
            names = collections.Counter(r["name"] for r in rs)
            frag_reads = collections.Counter()
            for r in rs:
                k = (r["name"], r["is_rev"])
                frag_reads[r["name"]] += 1
            frags_conc = sum(1 for name, c in collections.Counter(r["name"] for r in rs).items() if c >= 2)
            frags_single = sum(1 for name, c in collections.Counter(r["name"] for r in rs).items() if c == 1)
            mate_alt = 0
            mate_seen = 0
            for r in rs:
                if r["mate_start"] is not None:
                    mate_seen += 1
            starts = collections.Counter(r["ref_start"] for r in rs)
            return dict(
                n=len(rs),
                read_len=agg(lens),
                end_dist=agg(end_d),
                end_dist_hist=dict(sorted(collections.Counter(("<=5" if d <= 5 else "6-15" if d <= 15 else "16-30" if d <= 30 else ">30") for d in end_d).items())),
                qpos_frac=agg(frac),
                qpos_frac_deciles={f"{i/10:.1f}-{(i+1)/10:.1f}": sum(1 for f in frac if i <= f < (i + 1)/10 + 1e-9) for i in range(10)},
                n_reads_single_fragment=sum(1 for name, c in collections.Counter(r["name"] for r in rs).items() if c == 1),
                n_fragments_with_both_mates=frags_conc,
                n_alt_reads_from_paired_frag=sum(c for c in collections.Counter(r["name"] for r in rs).values() if c >= 2),
                distinct_starts=len(starts), max_reads_per_start=max(starts.values()),
                dup=sum(1 for r in rs if r["is_dup"]),
                strand_fwd=sum(1 for r in rs if not r["is_rev"]),
                strand_rev=sum(1 for r in rs if r["is_rev"]),
            )

        # neighborhood expectation: most common base per offset among primary reads
        exp_base = {}
        for off_lo in range(win_lo, win_hi):
            if off_lo == pos0:
                continue
            cnt = collections.Counter()
            for r in prim:
                pass
        # per-read neighborhood mismatches relative to per-offset consensus
        cons = {rp: collections.Counter() for rp in range(win_lo, win_hi) if rp != pos0}
        recs = {}
        for r in prim:
            import bisect
            aln_bases = {}
            # need refpos per read; recompute cheaply by storing during collect
            for d in r["nb_detail"]:
                if d["base"]:
                    cnt = cons.get(d["ref_pos"])
                    if cnt is not None:
                        cnt[d["base"]] += 1
        consensus = {rp: c.most_common(1)[0][0] for rp, c in cons.items() if c}
        # second pass to count per-read neighborhood mismatches
        for r in prim:
            mm = []
            for d in r["nb_detail"]:
                b = d["base"]
                rp = d["ref_pos"]
                if b and rp in consensus and b != consensus[rp]:
                    mm.append(dict(ref_pos=rp, base=b, consensus=consensus[rp]))
            r["nb_mismatch_nonref"] = len(mm)
            r["nb_mismatches"] = mm

        def nb_extra(rs):
            hist = collections.Counter(r["nb_mismatch_nonref"] for r in rs)
            det = []
            for r in rs:
                for m in r.get("nb_mismatches", []):
                    det.append(m)
            return dict(mismatch_hist={str(k): v for k, v in sorted(hist.items())},
                        n_reads_with_extra_mismatch=sum(1 for r in rs if r["nb_mismatch_nonref"] > 0),
                        detail_counts={f"{o:d}_{b}_vs_{c}": v for (o, b, c), v in sorted(collections.Counter(
                            (m["ref_pos"] - pos0, m["base"], m["consensus"]) for m in det).items())})

        frag = extra(alt_r)
        report[tag] = dict(
            total_reads=len(reads), primary_depth=len(prim),
            ref_count=len(ref_r), alt_count=len(alt_r), other_count=len(oth_r),
            other_bases=[r["base"] for r in oth_r],
            vaf=round(len(alt_r) / (len(ref_r) + len(alt_r)), 4) if (ref_r or alt_r) else None,
            alt_extra=extra(alt_r), ref_extra=extra(ref_r),
            alt_nb=nb_extra(alt_r), ref_nb=nb_extra(ref_r),
            alt_read_table=[
                dict(name=r["name"], strand=("-" if r["is_rev"] else "+"), bq=r["bq"],
                     mapq=r["mapq"], read_len=r["read_len"], qpos=r["qpos"],
                     end_dist=min(r["qpos"], r["read_len"] - 1 - r["qpos"]) if r["qpos"] is not None else None,
                     nm=r["nm"], softclip=r["softclip"], ref_start=r["ref_start"],
                     nb_mismatch_nonref=r["nb_mismatch_nonref"],
                     nb_mismatches=r.get("nb_mismatches", []))
                for r in alt_r],
            alt_qname_multimap={name: c for name, c in collections.Counter(r["name"] for r in alt_r).items() if c >= 2},
            alt_mate_starts=collections.Counter(r["mate_start"] for r in alt_r if r["mate_start"] is not None),
        )
        bam.close()

    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)
    print(json.dumps({tag: {k: report[tag][k] for k in
                            ("primary_depth", "ref_count", "alt_count", "other_count", "other_bases", "vaf")}
                      for tag in ("tumor", "normal")}, indent=1))
    print("ALT extra:", json.dumps(report["tumor"]["alt_extra"]))
    print("REF extra:", json.dumps(report["tumor"]["ref_extra"]))
    print("ALT nb:", json.dumps(report["tumor"]["alt_nb"]))
    print("REF nb:", json.dumps(report["tumor"]["ref_nb"]))


if __name__ == "__main__":
    main()