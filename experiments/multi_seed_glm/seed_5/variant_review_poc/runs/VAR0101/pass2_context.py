#!/usr/bin/env python
"""VAR0101 pass 2: (a) strand x read-mate cross-tab of REF reads at the locus,
(b) mismatch offsets within the ALT reads vs a pileup-consensus reference,
(c) neighbourhood error scan: for every column within +/-10bp, count C>T calls
so a context-wide error zone is visible. Read-only vs the two alignment files."""
import json, os, sys
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM, POS1 = "chr2", 241193889
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0101/pass2_features.json"
LO, HI = POS0 - 25, POS0 + 25


def scan(bam):
    # consensus ref per column in window
    cons = {}
    alts_by_col = {}
    bam.reset()
    for col in bam.pileup(CHROM, LO, HI, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        p = col.reference_pos
        obs = Counter(); alt_ct = 0; cov = 0; ed_list = []
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None:
                continue
            base = aln.query_sequence[qp].upper()
            cov += 1
            obs[base] += 1
            if base != cons_ref_hint:
                pass
        cons[p] = obs.most_common(1)[0][0] if obs else None
        alts_by_col[p] = (obs, cov)
    return cons, alts_by_col


def per_sample(bam, tag):
    bam.reset()
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None:
                continue
            base = a.query_sequence[qp].upper()
            bq = int(a.query_qualities[qp]) if a.query_qualities is not None else None
            qlen = a.query_length or len(a.query_sequence)
            nm = int(a.get_tag("NM")) if a.has_tag("NM") else None
            rows.append(dict(qname=a.query_name, base=base, bq=bq, mapq=int(a.mapping_quality),
                             is_rev=bool(a.is_reverse), r1=bool(a.is_read1), r2=bool(a.is_read2),
                             end_dist=min(qp, qlen - 1 - qp), nm=nm, start=int(a.reference_start)))
    ref_rows = [r for r in rows if r["base"] == "C"]
    alt_rows = [r for r in rows if r["base"] == "T"]
    crosstab = Counter((("fwd" if not r["is_rev"] else "rev"), ("r1" if r["r1"] else "r2")) for r in ref_rows)
    alt_xt = Counter((("fwd" if not r["is_rev"] else "rev"), ("r1" if r["r1"] else "r2")) for r in alt_rows)
    # mismatch offsets for alt reads: compare query bases to consensus over the read span
    cons_cons = {}
    bam.reset()
    for col in bam.pileup(CHROM, POS0 - 120, POS0 + 120, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        obs = Counter(pr.alignment.query_sequence[pr.query_position].upper()
                      for pr in col.pileups if pr.query_position is not None
                      and not (pr.alignment.is_secondary or pr.alignment.is_supplementary
                               or pr.alignment.is_duplicate or pr.alignment.is_qcfail))
        if obs:
            cons_cons[col.reference_pos] = obs.most_common(1)[0][0]
    alt_mm = []
    for r in alt_rows:
        for a in bam.fetch(CHROM, r["start"], POS1 + 1):
            if a.query_name != r["qname"]:
                continue
            if a.is_secondary or a.is_supplementary:
                continue
            mm = []
            for qp, rp in a.get_aligned_pairs(matches_only=True):
                if rp is None or rp < LO or rp > HI:
                    continue
                if a.query_sequence[qp].upper() != cons_cons.get(rp):
                    mm.append(rp - r["start"])
            alt_mm.append(dict(qname=r["qname"][:24], name=r["qname"], start=r["start"],
                               read_len=a.query_length, end_dist=r["end_dist"], nm=r["nm"],
                               mismatch_offsets_from_start=mm,
                               offset_of_variant=min((m for m in mm), default=None)))
            break  # first primary alignment matching the name and span
    # variant offset for the alt read: locus - start (with softclip correction)
    for r in rows:
        pass
    # neighbourhood alt-count scan (C>T and any non-ref call), +-25bp
    nb = {}
    bam.reset()
    for col in bam.pileup(CHROM, LO, HI, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        p = col.reference_pos
        obs = Counter(); cov = 0
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None:
                continue
            obs[a.query_sequence[qp].upper()] += 1; cov += 1
        if cov:
            nb[p] = dict(cov=cov, A=obs["A"], C=obs["C"], G=obs["G"], T=obs["T"])
    return dict(crosstab_ref={"|".join(map(str, k)): v for k, v in crosstab.items()},
                crosstab_alt={"|".join(map(str, k)): v for k, v in alt_xt.items()},
                n_ref=len(ref_rows), n_alt=len(alt_rows),
                alt_mismatch_offsets=alt_mm,
                ref_end_dist_med=sorted(r["end_dist"] for r in ref_rows)[len(ref_rows)//2],
                nbhd=nb)


if __name__ == "__main__":
    out = {}
    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        try:
            out[tag] = per_sample(bam, tag)
        finally:
            bam.close()
    with open(OUT, "w") as fh:
        json.dump(out, fh, indent=2, default=dict)
    for tag in ("tumor", "normal"):
        d = out[tag]
        print(f"[{tag}] REF cross-tab (strand,read): {dict(d['crosstab_ref'])}  ALT: {dict(d['crosstab_alt'])}")
        print(f"  ref end_dist median={d['ref_end_dist_med']}  refC={d['n_ref']} altT={d['n_alt']}")
        for m in d["alt_mismatch_offsets"]:
            print(f"    {m['qname'][:30]:32s} start={m['start']} voffset~{m['offset_of_variant']} "
                  f"len={m['read_len']} ed={m['end_dist']} nm={m['nm']} mm_offsets={m['mismatch_offsets_from_start']}")
        nb = d["nbhd"]
        print("  neighbourhood (pos: cov, nA/nC/nG/nT), only columns with any non-ref call:")
        for p in sorted(nb):
            b = nb[p]
            refb = max(("A", "C", "G", "T"), key=lambda x: b[x])
            nonref = sum(v for k, v in b.items() if k != refb)
            if nonref:
                print(f"    {p+1}: cov={b['cov']} ref={refb} "
                      f"A={b['A']} C={b['C']} G={b['G']} T={b['T']}")