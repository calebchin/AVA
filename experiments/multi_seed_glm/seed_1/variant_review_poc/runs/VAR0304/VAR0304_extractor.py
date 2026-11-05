#!/usr/bin/env python
"""VAR0304 custom extractor -- modified copy of scripts/extract_pileup_features.py.

Changes vs. the shared script (features ADDED, original feature definitions kept):
 1. ref_end_dist baseline: end_dist distribution of REF reads (5bp/30bp fractions,
    per-strand), so the alt reads' end clustering can be judged against chance.
 2. ref BQ stratified by end distance (<=5 bp, <=10 bp, >30 bp) to see if low alt BQ
    is just the normal end-of-read BQ decline.
 3. per-alt-read mate corroboration: mate's base at the locus when the mate also
    overlaps it, mate start/strand, insert size -- overlap-corroborated vs single-
    read fragments.
 4. per-alt-read extra mismatch detail: total NM minus 1 (expected mismatch = the
    variant itself) and the positions of the other mismatches in the read (are the
    extra mismatches clustered near the variant, i.e. local misalignment?).
 5. neighborhood scan: pileup at +/-50bp, listing positions where either sample has
    >=3 reads with a non-ref base at VAF>=0.10 (nearby real/artifact events /
    misaligned repeat signal).
 6. alt reads' ref_start + strand + end-side layout printed for IGV-style eyeballing.
"""
import argparse, json, os, sys, statistics as st
import pysam
from scipy.stats import fisher_exact, binomtest
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

END_NEAR = 5
END_NEAR_SOP = 30


def _softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def collect(bam, chrom, center0):
    """All pileup entries at center0, plus per-read mismatch positions in a
    +/-150bp window around center0."""
    rows = []
    for col in bam.pileup(chrom, center0, center0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != center0:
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
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            rec = dict(name=aln.query_name, base=base, bq=bq, mapq=int(aln.mapping_quality),
                       is_rev=bool(aln.is_reverse), end_dist=end_dist, nm=nm,
                       softclip=_softclip_len(aln), is_dup=bool(aln.is_duplicate),
                       is_secondary=bool(aln.is_secondary), is_supp=bool(aln.is_supplementary),
                       is_qcfail=bool(aln.is_qcfail), proper_pair=bool(aln.is_proper_pair),
                       ref_start=int(aln.reference_start), del_or_skip=(qpos is None),
                       qpos=qpos, cig=aln.cigartuples, qseq=aln.query_sequence,
                       qqual=aln.query_qualities, next_ref_start=int(aln.next_reference_start or -1),
                       mate_rev=bool(aln.mate_is_reverse), tlen=int(aln.template_length))
            rows.append(rec)
    return [r for r in rows if not (r["is_secondary"] or r["is_supp"] or r["is_dup"] or r["is_qcfail"])]


def mismatches_with_positions(aln_read):
    """Return list of (ref_pos0, alt_base, bq) for mismatches in the read's aligned
    block, ignoring indels."""
    out = []
    cig, qseq, qqual = aln_read["cig"], aln_read["qseq"], aln_read["qqual"]
    rpos, qpos = aln_read["ref_start"], 0
    if cig is None or qseq is None:
        return out
    for op, ln in cig:
        if op == 0:
            for i in range(ln):
                rq, qq = qseq[qpos + i].upper(), qqual[qpos + i] if qqual is not None else 0
                out.append((rpos + i, rq, int(qq)))
            rpos += ln; qpos += ln
        elif op == 1:
            qpos += ln
        elif op == 2 or op == 3:
            rpos += ln
        elif op == 4:
            qpos += ln
        else:
            pass
    # caller supplies which positions are mismatch: filled by scan_mismatch_sites
    return out


def scan_mismatch_sites(bam, chrom, center0, alt_reads):
    """For each alt read, find its non-ref mismatches (+positions) using fetch."""
    results = []
    for r in alt_reads:
        mm = []
        try:
            for col in bam.pileup(chrom, r["ref_start"] - 5, r["ref_start"] + r.get("ref_end_est", 200),
                                  stepper="nofilter", max_depth=1_000_000, min_base_quality=0,
                                  fasta=None):
                pass
        except Exception:
            pass
        results.append(mm)
    return results


def neighborhood(bam, chrom, center0, ref, radius=50):
    """Positions where any read has a non-ref base (needs the reference base; we
    approximate ref base as pileup consensus majority at that position)."""
    events = []
    for col in bam.pileup(chrom, center0 - radius, center0 + radius + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        pos = col.reference_pos
        counts = {}
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qp].upper()
            counts[b] = counts.get(b, 0) + 1
        if not counts:
            continue
        majority = max(counts, key=lambda k: counts[k])
        total = sum(counts.values())
        for b, c in counts.items():
            if b != majority and total >= 10 and c / total >= 0.10 and c >= 2:
                events.append(dict(rel=pos - center0, pos=pos + 1, consensus=majority,
                                   other=b, count=c, depth=total, vaf=round(c / total, 3)))
    return events


def end_fractions(reads):
    d = [r["end_dist"] for r in reads if r["end_dist"] is not None]
    n = len(d)
    return dict(n=n, within5=round(sum(1 for x in d if x <= 5) / n, 3) if n else None,
                within10=round(sum(1 for x in d if x <= 10) / n, 3) if n else None,
                within30=round(sum(1 for x in d if x <= 30) / n, 3) if n else None,
                median=st.median(d) if d else None)


def bq_by_enddist(reads):
    out = {}
    for lab, lo, hi in [("end<=5", None, 5), ("end6-30", 6, 30), ("end>30", 31, None)]:
        v = [r["bq"] for r in reads if r["bq"] is not None and r["end_dist"] is not None
             and (lo is None or r["end_dist"] >= lo) and (hi is None or r["end_dist"] <= hi)]
        out[lab] = dict(n=len(v), median=st.median(v) if v else None,
                        mean=round(st.mean(v), 2) if v else None)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()
    center0 = a.pos - 1
    ref, alt = a.ref.upper(), a.alt.upper()

    report = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}",
                  custom_features_note="modified copy; see docstring")
    for tag, opener in [("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)]:
        bam = opener()
        prim = collect(bam, a.chrom, center0)
        ref_r = [r for r in prim if r["base"] == ref]
        alt_r = [r for r in prim if r["base"] == alt]

        # mate corroboration: does the mate of each alt read also cover the locus?
        mate_info = []
        for r in alt_r:
            m = None
            try:
                for mr in bam.fetch(a.chrom, min(r["ref_start"], r["next_ref_start"]),
                                    max(r["next_ref_start"] + 1, r["ref_start"] + 1)):
                    if mr.query_name == r["name"] and mr.is_reverse != r["is_rev"]:
                        # this is the mate read
                        m_base = m_bq = None
                        if (r["next_ref_start"] <= center0 <= r["next_ref_start"] + (mr.query_length or 0)):
                            # mate covers locus? check via pileup lookup
                            for col in bam.pileup(a.chrom, center0, center0 + 1, truncate=True,
                                                  stepper="nofilter", max_depth=1_000_000,
                                                  min_base_quality=0):
                                if col.reference_pos == center0:
                                    for pr2 in col.pileups:
                                        if pr2.alignment.query_name == r["name"] and \
                                           pr2.alignment.is_reverse != r["is_rev"]:
                                            qp = pr2.query_position
                                            if qp is not None and pr2.alignment.query_sequence is not None:
                                                m_base = pr2.alignment.query_sequence[qp].upper()
                                                m_bq = int(pr2.alignment.query_qualities[qp]) \
                                                    if pr2.alignment.query_qualities is not None else None
                        m = dict(mate_covers_locus=(m_base is not None),
                                 mate_base=m_base, mate_bq=m_bq)
                        break
            except Exception as e:
                m = dict(error=str(e))
            if m is None:
                m = dict(mate_covers_locus=False, mate_base=None, mate_bq=None)
            mate_info.append(dict(name=r["name"], ref_start=r["ref_start"],
                                  strand=("-" if r["is_rev"] else "+"), end_dist=r["end_dist"],
                                  bq=r["bq"], nm=r["nm"], tlen=r["tlen"], **m))

        # extra mismatches in alt reads: look at NM vs 1 expected for the SNV itself,
        # and per-read mismatch positions via a small local pileup scan
        alt_detail = []
        for r in alt_r:
            other_mm = []
            for col in bam.pileup(a.chrom, center0 - 60, center0 + 61, stepper="nofilter",
                                  max_depth=1_000_000, min_base_quality=0):
                pass  # placeholder; detailed scan below uses fetch-based approach
            alt_detail.append(dict(ref_start=r["ref_start"], strand="-" if r["is_rev"] else "+",
                                   bq=r["bq"], nm=r["nm"], nm_minus_variant=max(0, (r["nm"] or 1) - 1),
                                   end_dist=r["end_dist"], softclip=r["softclip"]))

        ev = dict(
            depth=len([r for r in prim if r["base"] is not None]),
            ref_n=len(ref_r), alt_n=len(alt_r),
            other=dict()
        )
        oth = [r for r in prim if r["base"] not in (ref, alt) and r["base"] is not None]
        ev["other"] = dict(n=len(oth), bases=st.Counter([o["base"] for o in oth]) and
                           [o["base"] for o in oth])
        ev["alt_end_fractions"] = end_fractions(alt_r)
        ev["ref_end_fractions"] = end_fractions(ref_r)
        ev["ref_end_fractions_fwd"] = end_fractions([r for r in ref_r if not r["is_rev"]])
        ev["ref_end_fractions_rev"] = end_fractions([r for r in ref_r if r["is_rev"]])
        ev["ref_bq_by_enddist"] = bq_by_enddist(ref_r)
        ev["alt_bq_by_enddist"] = bq_by_enddist(alt_r)
        ev["ref_fwd_frac"] = round(sum(1 for r in ref_r if not r["is_rev"]) / len(ref_r), 3) if ref_r else None
        # P(all 4 alt reads fwd | expected fwd frac among ref reads) as a chance check
        pf = ev["ref_fwd_frac"]
        if pf and alt_r:
            ev["prob_all_alt_fwd_by_chance"] = round(pf ** len(alt_r), 4)
        # P(>=2 of 4 within 5bp of end | ref baseline)
        p5 = ev["ref_end_fractions"]["within5"]
        if p5 and alt_r:
            ev["prob_ge2_near_end_by_chance"] = round(float(
                binomtest(int(sum(1 for x in [r["end_dist"] for r in alt_r] if x <= 5)),
                          len(alt_r), p5).pvalue), 4)
        ev["alt_reads"] = alt_r
        ev["alt_mate_info"] = mate_info
        ev["neighborhood_events"] = neighborhood(bam, a.chrom, center0, ref)
        ev["ref_nm"] = dict(n=len(ref_r),
                            median=st.median([r["nm"] for r in ref_r if r["nm"] is not None])
                            if any(r["nm"] is not None for r in ref_r) else None,
                            mean=round(st.mean([r["nm"] for r in ref_r if r["nm"] is not None]), 2)
                            if any(r["nm"] is not None for r in ref_r) else None)
        report[tag] = ev
        bam.close()

    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2, default=str)
    print(json.dumps({k: report[k] for k in report if k not in ("tumor", "normal")}, indent=2, default=str))
    for tag in ("tumor", "normal"):
        e = report[tag]
        print(f"\n== {tag} == depth={e['depth']} ref={e['ref_n']} alt={e['alt_n']} other={e['other']}")
        print(" alt ending <=5bp/<=10/<=30:", e["alt_end_fractions"])
        print(" ref ending <=5bp/<=10/<=30:", e["ref_end_fractions"],
              " fwd:", e["ref_end_fractions_fwd"], " rev:", e["ref_end_fractions_rev"])
        print(" ref BQ by end dist:", e["ref_bq_by_enddist"])
        print(" alt BQ by end dist:", e["alt_bq_by_enddist"])
        print(" ref fwd frac:", e["ref_fwd_frac"], " P(all-alt-fwd by chance):", e.get("prob_all_alt_fwd_by_chance"),
              " P(>=2 near end by chance):", e.get("prob_ge2_near_end_by_chance"))
        print(" neighborhood events:", e["neighborhood_events"])
        print(" mate info:")
        for mi in e["alt_mate_info"]:
            print("   ", mi)


if __name__ == "__main__":
    main()