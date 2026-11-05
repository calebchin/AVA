#!/usr/bin/env python
"""VAR0167 custom extension: additional read-level features beyond the shared extractor.

Additions vs scripts/extract_pileup_features.py (copied locally, shared script untouched):
  - per-alt-read detail: read name, mate overlap of variant, fragment grouping
  - local deviation profile of alt reads vs a ref-read consensus in +/-20bp
  - +/-10bp window pileup context (nearby alt/other bases)
  - orientation-aware alt base (raw read base)
  - extended normal check at low base-quality thresholds
"""
import argparse, json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access  # noqa: E402

POS1 = 132378892
CHROM = "chr10"
REF, ALT = "T", "C"
HALF = 20


def softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def collect(bam):
    """All primary reads covering the position, with per-read info keyed by name."""
    pos0 = POS1 - 1
    out = []
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = bq = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    bq = int(aln.query_qualities[qpos])
            qlen = aln.query_length or len(aln.query_sequence) or 0
            out.append(dict(
                name=aln.query_name, base=base, bq=bq, mapq=int(aln.mapping_quality),
                is_rev=bool(aln.is_reverse), qpos=qpos, qlen=qlen, strand="-" if aln.is_reverse else "+",
                end_dist=(min(qpos, qlen - 1 - qpos) if qpos is not None and qlen else None),
                softclip=softclip_len(aln), nm=(int(aln.get_tag("NM"))
                                                if aln.has_tag("NM") else None),
                ref_start=int(aln.reference_start), ref_end=int(aln.reference_end or 0),
                mate_start=int(aln.next_reference_start) if aln.next_reference_start is not None else None,
                is_dup=bool(aln.is_duplicate), is_sec=bool(aln.is_secondary),
                is_supp=bool(aln.is_supplementary), is_qcfail=bool(aln.is_qcfail),
                cigar=str(aln.cigarstring)))
    return out


def window_pileup(reads, bam):
    """Count base composition at each position in +/-HALF bp."""
    pos0 = POS1 - 1
    lo, hi = pos0 - HALF, pos0 + HALF + 1
    res = []
    for col in bam.pileup(CHROM, lo, hi, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        tally = {"A": 0, "C": 0, "G": 0, "T": 0, "del": 0}
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None:
                tally["del"] += 1
            else:
                b = aln.query_sequence[qpos].upper()
                tally[b] = tally.get(b, 0) + 1
        res.append(dict(pos=p + 1, cov=sum(tally.values()), C=tally["C"], T=tally["T"],
                        A=tally["A"], G=tally["G"], N=tally.get("N", 0) + tally["del"]))
    return res


def local_deviation(alt_reads, ref_reads, bam):
    """For each alt read, count columns in +/-20bp where it deviates from ref-read consensus."""
    pos0 = POS1 - 1
    lo, hi = pos0 - HALF, pos0 + HALF + 1
    # ref consensus per position
    cons = {}
    for col in bam.pileup(CHROM, lo, hi, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=20, ignore_overlaps=False):
        tally = {}
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None:
                continue
            b = aln.query_sequence[qpos].upper()
            tally[b] = tally.get(b, 0) + 1
        if tally:
            cons[col.reference_pos] = max(tally, key=tally.get)
    out = []
    for r in alt_reads:
        # re-fetch read's aligned columns in window
        dev = 0
        checked = 0
        for col in bam.pileup(CHROM, max(lo, r["ref_start"]), min(hi, r["ref_end"]),
                              truncate=False, stepper="nofilter", max_depth=1_000_000,
                              min_base_quality=0, ignore_overlaps=True):
            if col.reference_pos not in cons:
                continue
            for pr in col.pileups:
                if pr.alignment.query_name == r["name"]:
                    qpos = pr.query_position
                    if qpos is None:
                        continue
                    b = pr.alignment.query_sequence[qpos].upper()
                    checked += 1
                    if b != cons[col.reference_pos]:
                        dev += 1
        out.append(dict(name=r["name"], checked=checked, dev=dev, dev_frac=round(dev / checked, 3) if checked else None))
    return out


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    treads = collect(bt)
    nreads = collect(bn)

    def alts(reads):
        return [r for r in reads if r["base"] == ALT and not (r["is_sec"] or r["is_supp"] or r["is_dup"] or r["is_qcfail"]) and r["base"] is not None]

    def refs(reads):
        return [r for r in reads if r["base"] == REF and not (r["is_sec"] or r["is_supp"] or r["is_dup"] or r["is_qcfail"]) and r["base"] is not None]

    report = {
        "variant_id": "VAR0167", "locus": f"{CHROM}:{POS1}", "ref": REF, "alt": ALT,
        "note": "extended read-level features only; no verdict",
    }

    for tag, reads, bam in (("tumor", treads, bt), ("normal", nreads, bn)):
        alt = alts(reads)
        ref = refs(reads)
        other = [r for r in reads if r["base"] not in (REF, ALT, None) and not (r["is_sec"] or r["is_supp"] or r["is_dup"] or r["is_qcfail"])]
        # raw read base orientation: forward read shows the same base as ref strand.
        # alt C on forward reads = C; on reverse reads the read base would be G (complement of C)
        fwd = [r for r in alt if not r["is_rev"]]
        rev = [r for r in alt if r["is_rev"]]
        # fragment grouping: read names may include mate suffix; group by name prefix
        frags = {}
        for r in alt:
            key = r["name"].split("/")[0]
            frags.setdefault(key, []).append(r)
        # mate overlap: mate start-end intersects the position?
        pos0 = POS1 - 1
        mate_cov = []
        for r in alt:
            ms = r["mate_start"]
            intersects = (ms is not None and ms <= pos0 + 1 and ms + r["qlen"] >= pos0)
            mate_cov.append(dict(name=r["name"], frag=r["name"].split("/")[0], mate_overlaps_site=bool(intersects)))
        det = [dict(name=r["name"], strand=r["strand"], bq=r["bq"], mapq=r["mapq"],
                    end_dist=r["end_dist"], nm=r["nm"], softclip=r["softclip"],
                    ref_start=r["ref_start"], ref_end=r["ref_end"], qlen=r["qlen"],
                    qpos=r["qpos"], mate_start=r["mate_start"], cigar=r["cigar"],
                    raw_base=r["base"], dup=r["is_dup"])
               for r in alt]
        window = window_pileup(refs, bam)
        devs = local_deviation(alt, ref, bam) if alt else []
        report[tag] = dict(
            depth=len([r for r in reads if not (r["is_sec"] or r["is_supp"] or r["is_dup"] or r["is_qcfail"]) and r["base"] is not None]),
            n_ref=len(ref), n_alt=len(alt), n_other=len(other),
            alt_fwd=len(fwd), alt_rev=len(rev),
            alt_fwd_raw_bases=[r["base"] for r in fwd],
            alt_rev_raw_bases=[r["base"] for r in rev],
            other_bases_detail=[dict(base=r["base"], bq=r["bq"], mapq=r["mapq"], strand=r["strand"]) for r in other],
            alt_per_read=det,
            alt_fragment_count=len(frags),
            alt_frag_sizes=sorted(len(v) for v in frags.values()),
            mate_overlap_info=mate_cov,
            dev_profile=devs,
            window=window,
        )
        # normal: extended low-BQ scan for any C-supporting reads (incl. low BQ)
        any_c = [dict(name=r["name"], bq=r["bq"], mapq=r["mapq"], strand=r["strand"],
                      end_dist=r["end_dist"], nm=r["nm"], ref_start=r["ref_start"],
                      mate_start=r["mate_start"], cigar=r["cigar"],
                      is_dup=r["is_dup"], is_sec=r["is_sec"], is_supp=r["is_supp"])
                 for r in reads if r["base"] == ALT]
        report[tag]["all_alt_flag_any_bq"] = any_c

    # fragment-level alt support in tumor: number of independent fragments, and whether
    # any fragment's BOTH mates cover and support the alt (duplex confirmation)
    report["summary"] = {
        "tumor": {k: report["tumor"][k] for k in
                  ("depth", "n_ref", "n_alt", "n_other", "alt_fwd", "alt_rev",
                   "alt_fragment_count", "alt_frag_sizes", "other_bases_detail")},
        "normal": {k: report["normal"][k] for k in
                   ("depth", "n_ref", "n_alt", "n_other", "alt_fwd", "alt_rev",
                    "alt_fragment_count", "all_alt_flag_any_bq", "other_bases_detail")},
    }
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0167/evidence.json", "w") as fh:
        json.dump(report, fh, indent=2)
    bt.close(); bn.close()
    print(json.dumps(report["summary"], indent=2))
    print("TUMOR dev profile:", json.dumps(report["tumor"]["dev_profile"]))
    print("TUMOR mate overlap:", json.dumps(report["tumor"]["mate_overlap_info"]))
    print("TUMOR alt per-read:", json.dumps(report["tumor"]["alt_per_read"]))
    print("NORMAL alt any:", json.dumps(report["normal"]["all_alt_flag_any_bq"]))
    print("TUMOR window C counts:", [(w["pos"], w["C"]) for w in report["tumor"]["window"] if w["C"] > 3])
    print("NORMAL window T/C:", [(w["pos"], w["T"], w["C"]) for w in report["normal"]["window"]])


if __name__ == "__main__":
    main()