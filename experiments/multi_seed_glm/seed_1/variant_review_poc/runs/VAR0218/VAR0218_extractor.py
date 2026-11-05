#!/usr/bin/env python
"""VAR0218 modified extractor copy -- read-level detail features on top of the
shared script (shared script untouched). Reads only the two alignment files.

Additions:
  * per-alt-read: read1/read2 flags, read coordinate of the alt base (fractional),
    mate start / apparent mate overlap with the locus (from TLEN), indels within
    +/-10bp of the site, soft-clip, and per-read MD-tag mismatch list within
    +/-30bp of the site (which bases, what quality, where in the read).
  * local sequence context: consensus base and non-ref fraction at +/-1,+2, plus
    whether alt reads share flanking non-reference mismatch sites.
Nothing label-like; no callers, no annotations, no databases.
"""
import json, sys
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr1", 17845756
REF, ALT = "A", "G"
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0218/evidence_extended.json"

pos0 = POS - 1
FLANK = 30


def softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def indel_near(aln):
    ins = deL = 0
    refp = aln.reference_start
    if aln.cigartuples is None:
        return 0, 0
    for op, l in aln.cigartuples:
        if op == 0 or op in (7, 8):
            refp += l
        elif op in (1,):
            if abs(refp - pos0) <= 10:
                ins += l
        elif op == 2:
            if abs(refp - pos0) <= 10:
                deL += l
            refp += l
        elif op == 3:
            if abs(refp - pos0) <= 10:
                deL += l
    return ins, deL


def mismatches(aln):
    out = []
    if aln.has_tag("MD") is False:
        return None  # MD absent: cannot derive
    try:
        pairs = aln.get_aligned_pairs(with_seq=True)
    except Exception:
        return None
    if not pairs:
        return None
    seq = aln.query_sequence
    quals = aln.query_qualities
    qlen = aln.query_length or (len(seq) if seq else 1)
    for p in pairs:
        if len(p) < 3:
            continue
        q, r, s = p
        if r is None or s is None or q is None:
            continue
        b = seq[q].upper()
        refb = s.upper()
        if b != refb and abs(r - pos0) <= FLANK:
            out.append(dict(ref_pos=r + 1, ref=refb, alt=b,
                            bq=(int(quals[q]) if quals is not None else None),
                            frac=round(q / qlen, 2)))
    return out


def mate_overlap_est(aln):
    """Estimate whether the mate overlaps the locus, from TLEN conventions."""
    if not aln.is_paired or aln.template_length is None:
        return None
    tlen = aln.template_length
    if tlen == 0:
        return None
    if tlen > 0:
        mate_start = aln.reference_start + tlen
    else:
        mate_start = aln.reference_start
    mate_end = mate_start + abs(tlen)
    return bool(mate_start <= pos0 < mate_end)


def sample_profile(bam):
    recs = []
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None:
                continue
            qlen = aln.query_length or len(aln.query_sequence)
            ins, deL = indel_near(aln)
            recs.append(dict(
                base=aln.query_sequence[qpos].upper(),
                bq=int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None,
                mapq=int(aln.mapping_quality),
                rev=bool(aln.is_reverse), read1=bool(aln.is_read1), read2=bool(aln.is_read2),
                qpos=qpos, qlen=qlen, frac=round(qpos / qlen, 2),
                end_dist=min(qpos, qlen - 1 - qpos),
                ref_start=int(aln.reference_start),
                mate_start=(int(aln.next_reference_start) if aln.next_reference_start >= 0 else None),
                mate_overlaps_site=mate_overlap_est(aln),
                ins_near=ins, del_near=deL, softclip=softclip_len(aln),
                nm=(int(aln.get_tag("NM")) if aln.has_tag("NM") else None),
                mm=mismatches(aln),
            ))
    return recs


def local_context(bam):
    ctx = {}
    for off in (-3, -2, -1, 1, 2, 3):
        p = pos0 + off
        bases = {}
        for col in bam.pileup(CHROM, p, p + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != p:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                    continue
                qpos = pr.query_position
                if qpos is None or aln.query_sequence is None:
                    continue
                b = aln.query_sequence[qpos].upper()
                bases[b] = bases.get(b, 0) + 1
        tot = sum(bases.values())
        ctx[POS + off] = dict(bases=bases,
                              consensus=(max(bases, key=bases.get) if bases else None),
                              nonref_frac=(round(1 - bases.get(REF, 0) / tot, 3) if tot else None))
    return ctx


def summarize(bam):
    recs = sample_profile(bam)
    alt = [r for r in recs if r["base"] == ALT]
    ref = [r for r in recs if r["base"] == REF]
    oth = [r for r in recs if r["base"] not in (REF, ALT)]

    alt_mm_sites = {}
    for r in alt:
        if r["mm"] is None:
            continue
        for m in r["mm"]:
            alt_mm_sites[m["ref_pos"]] = alt_mm_sites.get(m["ref_pos"], {}) or {}
            alt_mm_sites[m["ref_pos"]]["count"] = alt_mm_sites[m["ref_pos"]].get("count", 0) + 1
            alt_mm_sites[m["ref_pos"]]["alts"] = (alt_mm_sites[m["ref_pos"]].get("alts", "") + m["alt"])

    return dict(
        primary_depth=len(recs), ref=len(ref), alt=len(alt), other=len(oth),
        alt_table=[dict(strand="-" if r["rev"] else "+", read1=r["read1"], read2=r["read2"],
                        mq=r["mapq"], bq=r["bq"], qpos=r["qpos"], qlen=r["qlen"], frac=r["frac"],
                        end_dist=r["end_dist"], ref_start=r["ref_start"], mate_start=r["mate_start"],
                        mate_overlaps_site=r["mate_overlaps_site"],
                        ins_near=r["ins_near"], del_near=r["del_near"],
                        softclip=r["softclip"], nm=r["nm"], mm=r["mm"]) for r in alt],
        other_reads=[dict(base=r["base"], bq=r["bq"], mq=r["mapq"], rev=r["rev"],
                          end_dist=r["end_dist"], ref_start=r["ref_start"], nm=r["nm"])
                     for r in oth],
        ref_strand=dict(fwd=sum(1 for r in ref if not r["rev"]),
                        rev=sum(1 for r in ref if r["rev"]),
                        read1=sum(1 for r in ref if r["read1"]),
                        read2=sum(1 for r in ref if r["read2"])),
        alt_strand=dict(fwd=sum(1 for r in alt if not r["rev"]),
                        rev=sum(1 for r in alt if r["rev"]),
                        read1=sum(1 for r in alt if r["read1"]),
                        read2=sum(1 for r in alt if r["read2"])),
        flank_nonref_mismatch_sites=alt_mm_sites,
        context=local_context(bam),
    )


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    report = dict(locus=f"{CHROM}:{POS}", ref=REF, alt=ALT,
                  tumor=summarize(bt), normal=summarize(bn))
    bt.close(); bn.close()
    with open(OUT, "w") as fh:
        json.dump(report, fh, indent=2)
    print("wrote", OUT)


if __name__ == "__main__":
    main()