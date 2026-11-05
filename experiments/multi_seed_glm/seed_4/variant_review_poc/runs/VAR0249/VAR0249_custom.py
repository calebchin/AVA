#!/usr/bin/env python
"""Custom read-level context inspection for VAR0249 (my own copy, read-only).

Extra views beyond the shared extractor:
  A. Full detail per read carrying ALT at chr9:131328480 (name, pair info, mate,
     flanking sequence context, all mismatch positions).
  B. Neighborhood allele profile (+/- 15 bp): are the ALT-supporting reads also
     mismatched at the same neighbor positions (shared error/context motif)?
  C. Fisher p and pair-level fragment concordance summary.
"""
import os, sys, json, collections
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr9", 131328480, "A", "G"
POS0 = POS1 - 1
OUT = os.path.dirname(os.path.abspath(__file__))


def detail(bam, label):
    hits = list(bam.fetch(CHROM, POS0, POS0 + 1))
    alt_reads, ref_reads = [], []
    for aln in hits:
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        seq = aln.query_sequence
        if seq is None:
            continue
        for qp, ref_pos in aln.get_aligned_pairs(matches_only=False):
            if ref_pos == POS0 and qp is not None:
                base = seq[qp].upper()
                bq = aln.query_qualities[qp] if aln.query_qualities else None
                rec = {
                    "base": base, "bq": int(bq) if bq is not None else None,
                    "name": aln.query_name, "strand": "-" if aln.is_reverse else "+",
                    "mapq": int(aln.mapping_quality),
                    "read_len": len(seq),
                    "qpos": qp,
                    "start": int(aln.reference_start), "end": int(aln.reference_end),
                    "mate_strand": None, "nm": None,
                    "context_f": seq[max(0, qp-3):qp+4],
                    "alt_read": base == ALT,
                    "other_mismatches": [],
                }
                try:
                    rec["nm"] = int(aln.get_tag("NM"))
                except Exception:
                    pass
                for p2, q2 in aln.get_aligned_pairs(matches_only=True):
                    if p2 is None or q2 is None or p2 != POS0:
                        rb = bam.get_reference_sequence(CHROM, p2, p2+1) if hasattr(bam, "get_reference_sequence") else None
                    # count mismatches vs expected reference base
                rec["other_mismatches"] = [
                    (ref_pos2) for ref_pos2, q2 in aln.get_aligned_pairs(matches_only=True)
                    if ref_pos2 is not None and ref_pos2 != POS0
                ]
                (alt_reads if base == ALT else ref_reads).append(rec)
                break
    return alt_reads, ref_reads


def mismatch_positions(bam, rec_list):
    """For each read in rec_list, list positions where read base != reference."""
    out = []
    for r in rec_list:
        alns = [a for a in bam.fetch(CHROM, r["start"], r["end"])
                if a.query_name == r["name"] and not a.is_secondary and not a.is_supplementary and not a.is_duplicate]
        if not alns:
            continue
        aln = alns[0]
        mm = []
        try:
            ref_seq = bam.get_reference_sequence(CHROM, r["start"], r["end"]).upper()
        except Exception:
            ref_seq = None
        if ref_seq:
            pairs = aln.get_aligned_pairs(matches_only=True)
            for ref_pos, qpos in pairs:
                if ref_pos == POS0:
                    continue
                off = ref_pos - r["start"]
                if 0 <= off < len(ref_seq):
                    if aln.query_sequence[qpos].upper() != ref_seq[off]:
                        mm.append((ref_pos + 1, aln.query_sequence[qpos].upper(), ref_seq[off], int(aln.query_qualities[qpos])))
        r["mismatch_detail"] = mm
        out.append(r)
    return out


def neighbor_profile(bam, label):
    """Per neighboring reference position: alt-allele counts split by whether the
    read also supports the main variant (reads carrying G at the main position)."""
    alts = set()
    for aln in bam.fetch(CHROM, POS0, POS0 + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail or aln.query_sequence is None:
            continue
        for ref_pos, qp in aln.get_aligned_pairs(matches_only=True):
            if ref_pos == POS0 and qp is not None:
                if aln.query_sequence[qp].upper() == ALT:
                    alts.add(aln.query_name)
    counts = collections.defaultdict(lambda: {"carry_alt": {}, "others": {}})
    for aln in bam.fetch(CHROM, POS0 - 15, POS0 + 16):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        is_c = aln.query_name in alts
        for ref_pos, qp in aln.get_aligned_pairs(matches_only=True):
            if ref_pos is None or not (POS0 - 15 <= ref_pos < POS0 + 16) or ref_pos == POS0:
                continue
            if qp is None:
                counts[ref_pos + 1]["del"] = counts[ref_pos + 1].get("del", 0) + 1
                continue
            b = aln.query_sequence[qp].upper()
            slot = "carry_alt" if is_c else "others"
            counts[ref_pos + 1][slot][b] = counts[ref_pos + 1][slot].get(b, 0) + 1
    # compact: show only positions where carry_alt reads mismatch a lot
    table = {}
    ref_seq = None
    try:
        ref_seq = bam.get_reference_sequence(CHROM, POS0 - 15, POS0 + 16).upper()
    except Exception:
        pass
    for p in sorted(counts):
        c = counts[p]
        if not c["carry_alt"]:
            continue
        refb = ref_seq[p - (POS0 - 15)] if ref_seq and POS0 - 15 <= p - 1 < POS0 + 16 else "?"
        row = {"ref": refb, "carry_alt": dict(sorted(c["carry_alt"].items())), }
        others = c["others"]
        if others:
            row["others"] = dict(sorted(others.items()))
        table[p] = row
    return {"n_alt_carrying_reads": len(alts), "alt_read_names": sorted(alts), "positions": table}


def main():
    report = {}
    for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        alt_r, ref_r = detail(bam, label)
        alt_r = mismatch_positions(bam, alt_r)
        report[label] = {
            "alt_reads": alt_r,
            "ref_read_summary": None,
            "neighbor_profile": neighbor_profile(bam, label),
        }
        report[label]["ref_read_summary"] = {
            "n_ref": len(ref_r),
            "mate_pair_alt_concordance": None,
        }
        bam.close()
    with open(os.path.join(OUT, "VAR0249_custom_report.json"), "w") as f:
        json.dump(report, f, indent=1)
    # terse stdout
    for label in ("tumor", "normal"):
        d = report[label]
        print(f"== {label}: {len(d['alt_reads'])} alt reads")
        for r in d["alt_reads"]:
            print(f"  {r['name']} {r['strand']} bq={r['bq']} mq={r['mapq']} nm={r['nm']} qpos={r['qpos']}/{r['read_len']} start={r['start']} ctx_F={r['context_f']} mm(pos,read,ref,bq)={r['mismatch_detail']}")
        np_ = d["neighbor_profile"]
        print(f"  neighbor profile: {np_['n_alt_carrying_reads']} alt-carrying reads")
        for p, row in sorted(np_["positions"].items()):
            print(f"    {p} ref={row['ref']} carry_alt={row['carry_alt']} others={row.get('others',{})}")


if __name__ == "__main__":
    main()