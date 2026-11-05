#!/usr/bin/env python
"""VAR0078 custom context extractor (copy/extension of the shared script).

Changes vs the shared extract_pileup_features.py:
  1. WINDOW view: builds the tumour pileup consensus across pos-30..pos+30 and
     reports any minor-allele (context) mismatches, so we can tell whether the
     4 ALT reads are members of a local error/haplotype motif.
  2. FRAGMENT view: groups all reads covering the SNV by (qname); reports how
     many distinct fragments the ALT and REF support come from, and whether the
     two mates of an overlapping fragment agree on the base (mate concordance).
  3. INDEL view: reports indels (I/D at CIGAR) within +/-10 bp of the SNV among
     covering reads, since nearby indels cause local misregistration errors.
  4. For ALT reads: per-read CIGAR summary + full list of consensus-mismatch
     positions (which base, quality) instead of only an NM count.
  5. Normal sample: same fragment-view + the one ALT read's mismatch list.
Runs read-only over the same two alignment files via bam_access; adds nothing to
shared scripts.
"""
import json, os, sys, difflib
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr15", 75482456, "T", "A"
POS0 = POS1 - 1
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence_extra.json")


def mismatches_vs_consensus(aln, consensus):
    """Positions where this read's aligned base disagrees with the window consensus."""
    mis = []
    if aln.is_unmapped or aln.query_sequence is None:
        return mis
    pairs = aln.get_aligned_pairs(matches_only=True)
    for qpos, rpos in pairs:
        if rpos in consensus:
            b = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities else None
            if b != consensus[rpos][0]:
                mis.append(dict(rpos=rpos + 1, read=b, cons=consensus[rpos][0],
                                bq=bq, frac_minor=None))
    return mis


def window_consensus(bam, chrom, lo, hi, drop_qnames=None):
    cnt = {}
    for col in bam.pileup(chrom, lo, hi, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False,
                          region=f"{chrom}:{lo+1}-{hi}"):
        for pr in col.pileups:
            if drop_qnames and pr.alignment.query_name in drop_qnames:
                continue
            qpos = pr.query_position
            if qpos is None or pr.alignment.query_sequence is None:
                continue
            rpos = col.reference_pos
            b = pr.alignment.query_sequence[qpos].upper()
            cnt.setdefault(rpos, {})
            cnt[rpos][b] = cnt[rpos].get(b, 0) + 1
        if col.reference_pos + 1 > hi:
            break
    cons = {}
    for rpos, cc in cnt.items():
        tot = sum(cc.values())
        best_b, best_n = max(cc.items(), key=lambda kv: kv[1])
        minor = {b: (n, round(n / tot, 3)) for b, n in cc.items()
                 if b != best_b and n / tot >= 0.03}
        cons[rpos] = [best_b, tot, best_n / tot, minor]
    return cons


def fragment_view(bam, chrom, pos0, ref=REF, alt=ALT):
    """Group reads covering the SNV by fragment (qname); mate concordance."""
    frags = {}
    for a in bam.fetch(chrom, pos0, pos0 + 1):
        if a.is_unmapped or a.query_sequence is None:
            continue
        pairs = a.get_aligned_pairs(matches_only=True)
        qb = None
        for qpos, rpos in pairs:
            if rpos == pos0:
                qb = (a.query_sequence[qpos].upper(),
                      int(a.query_qualities[qpos]) if a.query_qualities else None,
                      min(qpos, a.query_length - 1 - qpos))
                break
        if qb is None:
            continue  # read covers region but base is del/skip
        f = frags.setdefault(a.query_name, dict(n=0, bases=[], mapq=[], is_rev=[],
                                                proper=a.is_proper_pair,
                                                dup=a.is_duplicate, sec=a.is_secondary,
                                                supp=a.is_supplementary,
                                                nm=[]))
        f["n"] += 1
        f["bases"].append(qb[0])
        f["mapq"].append(a.mapping_quality)
        f["is_rev"].append(a.is_reverse)
        f["nm"].append(int(a.get_tag("NM")) if a.has_tag("NM") else None)
    summary = []
    for qn, f in frags.items():
        bases = f["bases"]
        alt_here = sum(1 for b in bases if b == alt)
        other = [b for b in bases if b not in (ref, alt)]
        summary.append(dict(qname=qn[:4] + hex(hash(qn) & 0xfff), n_reads=f["n"],
                            bases=bases, alt_reads=alt_here, other=other,
                            mapq=f["mapq"], rev=f["is_rev"], nm=f["nm"]))
    prim = [f for f in frags.values() if not (f["sec"] or f["supp"] or f["dup"])]
    n_frag = len(prim)
    frag_alt = sum(1 for f in prim if any(b == alt for b in f["bases"]))
    frag_only_alt = sum(1 for f in prim if all(b == alt for b in f["bases"]))
    frag_discord = sum(1 for f in prim if len(f["bases"]) > 1
                       and any(b == alt for b in f["bases"])
                       and any(b == ref for b in f["bases"]))
    return dict(n_fragments_covering=n_frag, fragments_with_alt=frag_alt,
                fragments_all_alt=frag_only_alt, fragments_discordant=frag_discord,
                detail=summary)


def indel_window(bam, chrom, lo, hi):
    out = []
    for a in bam.fetch(chrom, lo, hi):
        if a.is_unmapped or a.cigartuples is None or a.query_sequence is None:
            continue
        rpos = a.reference_start
        qpos = 0
        for op, l in a.cigartuples:
            if op in (0, 7, 8):
                rpos += l; qpos += l
            elif op == 1:
                if lo - 10 <= rpos <= hi + 10:
                    out.append(dict(kind="ins", pos=rpos + 1, seq=a.query_sequence[qpos:qpos + l],
                                    len=l, name=a.query_name[:6], mapq=a.mapping_quality))
                qpos += l
            elif op == 2:
                if lo - 10 <= rpos <= hi + 10:
                    out.append(dict(kind="del", pos=rpos + 1, ref_skip=l, len=l,
                                    name=a.query_name[:6], mapq=a.mapping_quality))
                rpos += l
            elif op == 3:
                if lo - 10 <= rpos <= hi + 10:
                    out.append(dict(kind="skip", pos=rpos + 1, len=l,
                                    name=a.query_name[:6], mapq=a.mapping_quality))
                rpos += l
            elif op == 4:
                qpos += l
    return out[:60]


def alt_read_detail(bam, chrom, pos0, alt, consensus):
    rows = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if pr.query_position is None or aln.query_sequence is None:
                continue
            if aln.query_sequence[pr.query_position].upper() != alt:
                continue
            cig = "".join(f"{l}{c}" for c, l in zip(
                "MIDNSHP=X", [x for x in aln.cigarstring.replace("<", "S").split()])) if False else aln.cigarstring
            mis = mismatches_vs_consensus(aln, consensus) if consensus else []
            rows.append(dict(qname=aln.query_name, strand=("-" if aln.is_reverse else "+"),
                             bq=int(aln.query_qualities[pr.query_position]),
                             mapq=aln.mapping_quality,
                             end_dist=min(pr.query_position, aln.query_length - 1 - pr.query_position),
                             read_len=aln.query_length,
                             start=aln.reference_start + 1,
                             cigar=cig, nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
                             proper_pair=aln.is_proper_pair,
                             mate_start=(aln.next_reference_start + 1),
                             cons_mismatches=mis,
                             flags=dict(dup=aln.is_duplicate, sec=aln.is_secondary,
                                        supp=aln.is_supplementary, qcfail=aln.is_qcfail)))
    return rows


def main():
    res = {}
    bt = bam_access.open_tumor()
    lo, hi = POS0 - 30, POS0 + 31
    # consensus EXCLUDING the alt-flagged read names, so a true alt does not
    # skew window consensus; we build two: all-reads and alt-excluded.
    alt_names = set()
    for col in bt.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                         max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos == POS0:
            for pr in col.pileups:
                if pr.query_position is not None and pr.alignment.query_sequence is not None:
                    if pr.alignment.query_sequence[pr.query_position].upper() == ALT:
                        alt_names.add(pr.alignment.query_name)
    cons_all = window_consensus(bt, CHROM, lo, hi)
    cons_noalt = window_consensus(bt, CHROM, lo, hi, drop_qnames=alt_names)
    minors = {r + 1: cons_noalt[r] for r in range(lo, hi)
              if r in cons_noalt and cons_noalt[r][3]}
    res["tumor_alt_read_names_hidden"] = len(alt_names)
    res["tumor_window_minor_alleles"] = minors
    res["tumor_alt_read_detail"] = alt_read_detail(bt, CHROM, POS0, ALT, cons_all)
    res["tumor_fragments"] = fragment_view(bt, CHROM, POS0)
    res["tumor_indels_10bp"] = indel_window(bt, CHROM, lo, hi)
    bt.close()

    bn = bam_access.open_normal()
    nalt_rows = alt_read_detail(bn, CHROM, POS0, ALT, window_consensus(bn, CHROM, lo, hi))
    res["normal_alt_read_detail"] = nalt_rows
    res["normal_fragments"] = fragment_view(bn, CHROM, POS0)
    res["normal_indels_10bp"] = indel_window(bn, CHROM, POS0 - 30, POS0 + 31)
    bn.close()

    with open(OUT, "w") as fh:
        json.dump(res, fh, indent=2)
    print(json.dumps({k: v for k, v in res.items()
                      if k not in ("tumor_fragments",)},
                     indent=1)[:6000])
    print("FRAGMENTS tumor:", res["tumor_fragments"]["n_fragments_covering"],
          "with_alt:", res["tumor_fragments"]["fragments_with_alt"],
          "all_alt:", res["tumor_fragments"]["fragments_all_alt"],
          "discordant:", res["tumor_fragments"]["fragments_discordant"])
    print("FRAGMENTS normal:", res["normal_fragments"]["n_fragments_covering"],
          "with_alt:", res["normal_fragments"]["fragments_with_alt"])
    print("full:", OUT)


if __name__ == "__main__":
    main()