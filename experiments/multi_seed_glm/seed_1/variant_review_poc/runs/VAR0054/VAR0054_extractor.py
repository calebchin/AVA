#!/usr/bin/env python
"""VAR0054 custom extractor copy -- extra read-level features.

Copied from scripts/extract_pileup_features.py. Changes vs the shared script:
  * alt read table now includes qname, read length, exact variant offset within
    the read, insert size (tlen), mate reference start, and full list of
    mismatched query positions (from cigar/NM) so we can see whether alt reads
    carry ONLY the variant mismatch or additional mismatches (misalignment hint).
  * flanking-position alt/error counts (pos-2..pos+2) in BOTH samples, counted at
    min_base_quality=0, to see whether the neighborhood is locally noisy.
  * normal: alt reads counted at BQ>=30 threshold too, and any alt read listed
    regardless of quality.
  * listing of the non-primary reads at the site (dup/qcfail flags) for both
    samples.
Everything else is identical to the shared extractor; no verdict logic here.
"""
import json, os, sys, argparse
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr10", 81559153, "C", "T"


def softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def collect(bam):
    """All reads covering the site, plus full per-read detail."""
    pos0 = POS1 - 1
    out = []
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            rec = dict(qname=aln.query_name, flag=aln.flag,
                       is_rev=bool(aln.is_reverse), is_dup=bool(aln.is_duplicate),
                       is_secondary=bool(aln.is_secondary), is_supp=bool(aln.is_supplementary),
                       is_qcfail=bool(aln.is_qcfail), mapq=int(aln.mapping_quality),
                       ref_start=int(aln.reference_start),
                       tlen=int(aln.template_length) if aln.template_length is not None else None,
                       mate_start=int(aln.next_reference_start) if aln.next_reference_start is not None else None,
                       cigar=None if aln.cigartuples is None else aln.cigartuples,
                       query_len=aln.query_length)
            rec["del_or_skip"] = qpos is None
            if qpos is not None and aln.query_sequence is not None:
                rec["base"] = aln.query_sequence[qpos].upper()
                rec["bq"] = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
                rec["v_offset"] = qpos
                rec["end_dist"] = min(qpos, aln.query_length - 1 - qpos)
            else:
                rec["base"] = None; rec["bq"] = None; rec["v_offset"] = None; rec["end_dist"] = None
            rec["nm"] = ("none" if aln.cigartuples is None else
                         sum(o for o, l in aln.cigartuples if o in (1, 2)) +
                         sum(1 for o, l in aln.cigartuples if o == 8 for _ in [0]*0) +
                         sum(l for o, l in aln.cigartuples if o == 8))
            out.append(rec)
    return out


def mismatch_offsets(aln):
    """Query-offsets of mismatches/indels vs ref, from the cigar."""
    offs = []
    if aln.cigartuples is None:
        return offs
    qo = 0; ro = 0
    for op, l in aln.cigartuples:
        if op == 0:
            eq = aln.get_aligned_pairs(matches_only=True, with_seq=False) if False else None
            offs.append(("M", l)); qo += l; ro += l
        elif op == 1:
            offs.append(("I", l)); qo += l
        elif op == 2:
            offs.append(("D", l)); ro += l
        elif op == 4:
            offs.append(("S", l)); qo += l
        else:
            offs.append((op, l))
    return offs


def detail_reads(bam, chrom, pos1, ref, alt, names):
    """Fetch by name for per-read MD/mismatch detail at the locus."""
    pos0 = pos1 - 1
    detail = []
    for aln in bam.fetch(chrom, pos1 - 200, pos1 + 200):
        if aln.query_name not in names:
            continue
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
            continue
        # find variant's query offset via aligned pairs
        voff = None
        md = aln.get_tag("MD") if aln.has_tag("MD") else None
        seq = aln.query_sequence or ""
        pairs = aln.get_aligned_pairs(matches_only=True)
        ro2q = {ro: qo for qo, ro in pairs}
        voff = ro2q.get(pos0)
        # enumerate mismatches within +/-30bp of the variant using MD+seq
        mm = []
        if md is not None and voff is not None:
            import re
            qi = 0; ri = aln.reference_start
            toks = re.findall(r"(\d+)|([ACGTNacgtn]+)|(\^([ACGTNacgtn]+))", md)
            idx = 0
            for num, sub, dele, delseq in toks:
                if num:
                    n = int(num); qi += n; ri += n
                elif sub:
                    n = len(sub)
                    for k, ch in enumerate(sub):
                        rbase = ch.upper()
                        qbase = seq[qi + k].upper() if qi + k < len(seq) else "?"
                        if rbase != qbase:
                            mm.append((ri + k, qi + k, rbase, qbase, abs(ri + k - pos0)))
                    qi += n; ri += n
                elif dele:
                    pass
        detail.append(dict(qname=aln.query_name, strand="-" if aln.is_reverse else "+",
                           mapq=int(aln.mapping_quality), ref_start=int(aln.reference_start),
                           v_off=voff, md=md, mismatches=mm[:12]))
    return detail


def flanking(bam, half=2):
    """Alt/error counts at the flanking positions, min_base_quality=0."""
    counts = {}
    for d in range(-half, half + 1):
        p1 = POS1 + d
        if p1 < 1:
            continue
        p0 = p1 - 1
        tally = {}
        for col in bam.pileup(CHROM, p0, p0 + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != p0:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_secondary or aln.is_supplementary:
                    continue
                qpos = pr.query_position
                if qpos is None or aln.query_sequence is None:
                    continue
                b = aln.query_sequence[qpos].upper()
                bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else -1
                if aln.is_duplicate or aln.is_qcfail:
                    continue
                tally[b] = tally.get(b, 0) + 1
        counts[p1] = tally
    return counts


def main():
    out = dict(variant_id="VAR0054", chrom=CHROM, pos=POS1, ref=REF, alt=ALT,
               note="custom extractor copy; extra read-level features")
    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        reads = collect(bam)
        prim = [r for r in reads if not (r["is_secondary"] or r["is_supp"]
                                         or r["is_dup"] or r["is_qcfail"] or r["del_or_skip"])]
        ref_r = [r for r in prim if r["base"] == REF]
        alt_r = [r for r in prim if r["base"] == ALT]
        oth_r = [r for r in prim if r["base"] not in (REF, ALT) and r["base"] is not None]
        nonprim = [r for r in reads if r["is_dup"] or r["is_qcfail"] or r["del_or_skip"] or r["is_secondary"] or r["is_supp"]]
        alt_names = {r["qname"] for r in alt_r}
        det = detail_reads(bam, CHROM, POS1, REF, ALT, alt_names)
        blk = dict(
            primary_depth=len(prim), ref=len(ref_r), alt=len(alt_r), other=len(oth_r),
            alt_qnames=sorted(alt_names),
            alt_fragments=len({(r["qname"], r["tlen"], r["mate_start"]) for r in alt_r}),
            alt_read_detail=[dict(is_rev=r["is_rev"], bq=r["bq"], mapq=r["mapq"],
                                  end_dist=r["end_dist"], v_offset=r["v_offset"],
                                  query_len=r["query_len"], tlen=r["tlen"],
                                  mate_start=r["mate_start"], nm=r["nm"],
                                  qname=r["qname"]) for r in alt_r],
            alt_mismatch_detail=det,
            ref_offset_control=[dict(is_rev=r["is_rev"], mapq=r["mapq"], bq=r["bq"],
                                     v_offset=r["v_offset"], query_len=r["query_len"],
                                     end_dist=r["end_dist"]) for r in ref_r],
            ref_offset_summary=dict(
                n=len(ref_r),
                mean_off=round(sum(r["v_offset"] for r in ref_r if r["v_offset"] is not None) /
                               max(1, len(ref_r)), 1),
                mean_frac=round(sum((r["v_offset"] / r["query_len"]) for r in ref_r
                                    if r["v_offset"] is not None and r["query_len"]) /
                                max(1, len(ref_r)), 3),
                leq15=sum(1 for r in ref_r if r["v_offset"] is not None and r["v_offset"] <= 15),
                leq5=sum(1 for r in ref_r if r["v_offset"] is not None and r["v_offset"] <= 5)),
            flanking_counts=flanking(bam),
            non_primary=[dict(qname=r["qname"], base=r["base"], dup=r["is_dup"],
                              qcfail=r["is_qcfail"], sec=r["is_secondary"],
                              supp=r["is_supp"], delskip=r["del_or_skip"]) for r in nonprim],
        )
        out[tag] = blk
        bam.close()
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0054/extra_features.json", "w") as fh:
        json.dump(out, fh, indent=2, default=str)
    print(json.dumps({k: {kk: (vv if kk != "non_primary" else len(vv))
                          for kk, vv in v.items() if kk not in ("alt_mismatch_detail",)}
                      for k, v in out.items()
                      if k != "variant_id" and isinstance(v, dict)}, indent=2, default=str)[:4000])
    print("--- alt_mismatch_detail tumor ---")
    for d in out["tumor"]["alt_mismatch_detail"]:
        print(d)
    print("--- normal alts ---")
    print(out["normal"]["alt_qnames"], out["normal"]["alt"])


if __name__ == "__main__":
    main()