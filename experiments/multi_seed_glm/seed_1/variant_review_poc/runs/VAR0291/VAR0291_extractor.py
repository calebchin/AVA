#!/usr/bin/env python
"""VAR0291 custom read-level analysis (modified copy of extract_pileup_features.py).

Changes vs the shared script (additions only):
  1. window +/-10bp around chr6:64138235: per-flank-position base spectra computed
     separately among ALT reads vs REF reads -> local mismatch cluster signature
  2. for each alt read: exact base position along the read (qpos/qlen fraction),
     full CIGAR, read length
  3. mate-pair check: bases called by the MATES of alt reads at the locus (fragment-
     level confirmation)
  4. base-quality vector of alt reads at the locus vs neighboring bases (is BQ=11 a
     general quality dip in those reads, or specific to that base?)
"""
import json, os, sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr6", 64138235, "G", "A"
POS0 = POS1 - 1
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "evidence.json")


def collect(bam):
    """One pass: per-read dict of name -> {start, rev, mapq, nm, locus_base, locus_bq,
    qpos, qlen, cigar, alt_flag, bases{rel_pos: (base,bq)}}"""
    reads = {}
    # base calls at the locus and at each flank position
    for col in bam.pileup(CHROM, POS0 - 10, POS0 + 11, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if p < POS0 - 10 or p > POS0 + 10:
            continue
        for pr in col.pileups:
            aln, qpos = pr.alignment, pr.query_position
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            if aln.query_sequence is None or qpos is None:
                continue
            key = (aln.query_name, int(aln.reference_start), aln.is_reverse)
            d = reads.setdefault(key, {"bases": {}})
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities else None
            d["bases"][p - POS0] = (aln.query_sequence[qpos].upper(), bq)
    # read-level metadata via region fetch
    for aln in bam.fetch(CHROM, POS0 - 200, POS0 + 200):
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
            continue
        key = (aln.query_name, int(aln.reference_start), aln.is_reverse)
        if key in reads:
            r = reads[key]
            r["mapq"] = int(aln.mapping_quality)
            r["nm"] = aln.get_tag("NM") if aln.has_tag("NM") else None
            r["qlen"] = len(aln.query_sequence)
            r["cigar"] = (op * 10 + l for op, l in [])  # placeholder
            r["cigar_list"] = [(op, l) for op, l in (aln.cigartuples or [])]
            r["end"] = int(aln.reference_end)
            r["proper_pair"] = bool(aln.is_proper_pair)
            r["mate_start"] = aln.next_reference_start
    return reads


def summarize(bam, label):
    reads = collect(bam)
    # locus base per read
    for key, r in reads.items():
        loc = r["bases"].get(0)
        r["base"] = loc[0] if loc else None
        r["bq"] = loc[1] if loc else None
    prim = {k: r for k, r in reads.items() if r.get("base") in (REF, ALT)}
    alt = {k: r for k, r in prim.items() if r["base"] == ALT}
    ref = {k: r for k, r in prim.items() if r["base"] == REF}

    # 1. flanking spectra
    flank = {}
    for rel in range(-10, 11):
        d = {"alt": {}, "ref": {}}
        for k, r in alt.items():
            b = r["bases"].get(rel)
            if b:
                d["alt"][b[0]] = d["alt"].get(b[0], 0) + 1
        for k, r in ref.items():
            b = r["bases"].get(rel)
            if b:
                d["ref"][b[0]] = d["ref"].get(b[0], 0) + 1
        flank[rel] = d

    # 2. alt-read detail
    alt_rows = []
    for (name, start, rev), r in sorted(alt.items(), key=lambda kv: kv[1]["bq"] if kv[1]["bq"] is not None else 99):
        bq_vec = {rel: r["bases"][rel] for rel in range(-6, 7) if rel in r["bases"] and rel != 0}
        bq_list = [v[1] for v in bq_vec.values() if v[1] is not None]
        alt_rows.append(dict(
            name=name, strand=("-" if rev else "+"), start=start,
            bq=r["bq"], mapq=r["mapq"], nm=r.get("nm"), qpos_rel=None,
            qlen=r.get("qlen"), cigar=r.get("cigar_list"),
            neighbor_mean_bq=round(st.mean(bq_list), 1) if bq_list else None,
            neighbor_bases="".join(b[0] for rel in range(-5, 6) if rel != 0
                                   and rel in r["bases"] for b in [r["bases"][rel]]),
        ))
    # 3. qpos fraction: recompute via cigar-less approach -> use pileup again at locus only
    qp_fracs = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if pr.query_position is None or aln.query_sequence is None:
                continue
            if aln.query_sequence[pr.query_position].upper() == ALT:
                qlen = len(aln.query_sequence)
                qp_fracs.append(dict(name=aln.query_name,
                                     qpos=pr.query_position, qlen=qlen,
                                     frac=round(pr.query_position / (qlen - 1), 3)))
    for row in alt_rows:
        for q in qp_fracs:
            if q["name"] == row["name"]:
                row["qpos_rel"] = q["qpos"]
                row["frac_along"] = q["frac"]
                row["from_read_end_3p"] = q["qlen"] - 1 - q["qpos"]
    # 4. mates of alt reads
    mates = []
    for (name, start, rev), r in alt.items():
        ms = r.get("mate_start")
        mate_base = None
        for key, rr in reads.items():
            if key[0] == name and key[1] != start:
                mate_base = rr.get("base")
        mates.append(dict(name=name, mate_start=ms, mate_base_at_locus=mate_base))
    out = dict(label=label, n_ref=len(ref), n_alt=len(alt), flank=flank,
               alt_rows=alt_rows, mates=mates)
    return out


def main():
    bt, bn = bam_access.open_tumor(), bam_access.open_normal()
    rep = {"tumor": summarize(bt, "tumor"), "normal": summarize(bn, "normal")}
    bt.close(); bn.close()
    outp = OUT + ".custom"
    with open(outp, "w") as fh:
        json.dump(rep, fh, indent=2, default=str)
    print("custom:", outp)
    for s in ("tumor", "normal"):
        d = rep[s]
        print(f"== {s}: ref={d['n_ref']} alt={d['n_alt']}")
        for r in d["alt_rows"]:
            print("  ", r)
        print("  mates:", d["mates"])
        print("  flank:")
        for rel in sorted(d["flank"]):
            print(f"    {rel:+d}: alt={d['flank'][rel]['alt']} ref={d['flank'][rel]['ref']}")


if __name__ == "__main__":
    main()