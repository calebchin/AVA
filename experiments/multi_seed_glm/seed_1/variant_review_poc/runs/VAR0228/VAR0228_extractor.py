#!/usr/bin/env python
"""VAR0228 custom extractor — additional derived read-level features on top of the
shared extract_pileup_features.py (shared script NOT modified; a copy was made per
instructions). Extra features:
  * per-base read lists at the locus (identity of 'other' bases, low-MQ reads)
  * alt-read pair/template detail: mates, overlapping-pair detection, neighbor bases
  * read-orientation info (distance from left/right end in original read orientation)
  * CIGAR indel (I/D) scan +-10bp and per-column consensus profile in the window
Only the two alignment files are opened (via bam_access). No verdict emitted.
"""
import argparse, json, sys
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access


def refpos_to_qpos(aln, target0):
    """Map a reference position to a query index for this alignment (or None)."""
    rp = aln.reference_start
    qp = 0
    for op, l in (aln.cigartuples or []):
        if op in (0, 7, 8):
            if rp <= target0 < rp + l:
                return qp + (target0 - rp)
            rp += l
            qp += l
        elif op == 1:
            qp += l
        elif op == 2 or op == 3:
            rp += l
        elif op == 4:
            qp += l
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()
    pos0 = a.pos - 1
    ref = a.ref.upper()
    alt = a.alt.upper()
    FL = 10

    report = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}",
                  ref=ref, alt=alt, flank_bp=FL,
                  note="custom derived features for VAR0228 (shared extractor unmodified)")

    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        r = {}

        # ---- 1. all reads at the locus, grouped by base ----
        per_base = {}
        lowmq_all = 0
        for col in bam.pileup(a.chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0,
                              ignore_overlaps=False):
            if col.reference_pos != pos0:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                qpos = pr.query_position
                if aln.mapping_quality < 20:
                    lowmq_all += 1
                b = None
                if qpos is not None and aln.query_sequence is not None:
                    b = aln.query_sequence[qpos].upper()
                per_base.setdefault(b, []).append(dict(
                    qname=aln.query_name, rev=aln.is_reverse,
                    mapq=aln.mapping_quality,
                    bq=int(aln.query_qualities[qpos]) if (qpos is not None and aln.query_qualities is not None) else None,
                    ref_start=aln.reference_start, mate_start=aln.next_reference_start,
                    mate_rev=aln.mate_is_reverse, tlen=aln.template_length,
                    dup=aln.is_duplicate, sec=aln.is_secondary, supp=aln.is_supplementary))
        r["low_mapq_lt20_all_reads"] = lowmq_all
        r["counts_by_base"] = {str(k) if k is not None else "None": len(v)
                               for k, v in per_base.items()}
        r["reads_at_locus_other_or_del"] = per_base.get(None, []) + [
            x for b, lst in per_base.items() if b not in (ref, alt, None) for x in lst]

        # ---- 2. detailed alt-read records ----
        altd = []
        alt_raw = per_base.get(alt, [])
        prim_alt = [x for x in alt_raw if not (x["dup"] or x["sec"] or x["supp"])]
        for x in prim_alt:
            d = dict(x)
            rec = None
            for aln in bam.fetch(a.chrom, x["ref_start"], x["ref_start"] + 1000):
                if aln.query_name == x["qname"] and aln.reference_start == x["ref_start"] \
                        and aln.is_reverse == x["rev"]:
                    rec = aln
                    break
            if rec is not None:
                qlen = rec.query_length or len(rec.query_sequence)
                qpos = refpos_to_qpos(rec, pos0)
                d["query_len"] = qlen
                if qpos is not None:
                    d["d_from_left_end"] = qpos
                    d["d_from_right_end"] = qlen - 1 - qpos
                seq = rec.query_sequence
                for off, key in ((-2, "m2"), (-1, "m1"), (1, "p1"), (2, "p2")):
                    qq = (qpos or 0) + off
                    d[key] = seq[qq].upper() if (qpos is not None and 0 <= qq < len(seq)) else None
                d["softclip_len"] = sum(l for op, l in (rec.cigartuples or []) if op == 4)
                d["cigar"] = "".join(f"{l}{'MIDNSHPX*='[op]}" for op, l in (rec.cigartuples or []))
                # mate check: does the mate overlap the locus, and with which base?
                d["mate_covers_locus"] = False
                d["mate_base"] = None
                try:
                    mate_align = bam.mate(rec)
                except (ValueError, OSError) as e:
                    mate_align = None
                if mate_align is not None:
                    if mate_align.reference_start <= pos0 < (mate_align.reference_end or 0):
                        mq = refpos_to_qpos(mate_align, pos0)
                        if mq is not None and mate_align.query_sequence:
                            d["mate_covers_locus"] = True
                            d["mate_base"] = mate_align.query_sequence[mq].upper()
            altd.append(d)
        r["alt_reads_detail"] = altd
        # overlapping read pairs: alt reads whose mate start matches another alt read's start
        ov = []
        for i in range(len(altd)):
            for j in range(len(altd)):
                if i < j and altd[i]["mate_start"] == altd[j]["ref_start"] \
                        and altd[j]["mate_start"] == altd[i]["ref_start"]:
                    ov.append((altd[i]["qname"], altd[j]["qname"]))
        r["alt_overlapping_pair_count"] = len(ov)
        r["alt_overlapping_pairs"] = ov
        r["alt_distinct_mate_starts"] = sorted({d["mate_start"] for d in altd})

        # ---- 3. CIGAR indel scan +-FL ----
        indels = []
        for aln in bam.fetch(a.chrom, pos0 - FL, pos0 + FL + 1):
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            rp = aln.reference_start
            for op, l in (aln.cigartuples or []):
                if op == 2 and pos0 - FL <= rp < pos0 + FL + 1:
                    indels.append(dict(kind="D", refpos0=rp, length=l, mapq=aln.mapping_quality,
                                       qname=aln.query_name))
                elif op == 1 and pos0 - FL <= rp < pos0 + FL + 1:
                    indels.append(dict(kind="I", refpos0=rp, length=l, mapq=aln.mapping_quality,
                                       qname=aln.query_name))
                if op in (0, 2, 3, 7, 8):
                    rp += l
        r["indels_window"] = indels[:50]
        r["n_reads_with_indel_window"] = len(indels)

        # ---- 4. per-column profile across window (context / homopolymer check) ----
        prof = {}
        for col in bam.pileup(a.chrom, pos0 - FL, pos0 + FL + 1, truncate=False,
                              stepper="nofilter", max_depth=1_000_000,
                              min_base_quality=0, ignore_overlaps=False):
            counts = {}
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                    continue
                qpos = pr.query_position
                if qpos is None or aln.query_sequence is None:
                    continue
                b = aln.query_sequence[qpos].upper()
                counts[b] = counts.get(b, 0) + 1
            cons = max(counts, key=counts.get) if counts else "?"
            prof[col.reference_pos] = dict(consensus=cons, cov=sum(counts.values()),
                                           alt_like=counts.get(alt, 0) - counts.get(ref, 0))
        r["window_consensus"] = "".join(prof.get(p, {}).get("consensus", "?")
                                        for p in range(pos0 - FL, pos0 + FL + 1))
        r["window_profile"] = {str(p + 1): prof[p] for p in sorted(prof)}
        report[tag] = r
        bam.close()

    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2, default=str)
    print(f"wrote {a.out}")
    for tag in ("tumor", "normal"):
        rr = report[tag]
        print(f"--- {tag}: counts={rr['counts_by_base']} lowMQ_all={rr['low_mapq_lt20_all_reads']}")
        print(f"    window_consensus={rr['window_consensus']} indels={rr['n_reads_with_indel_window']}")
        print(f"    overlap_pairs={rr['alt_overlapping_pair_count']} details:")
        for d in rr["alt_reads_detail"]:
            print("      ", {k: d.get(k) for k in (
                "qname", "rev", "mapq", "bq", "d_from_left_end", "d_from_right_end",
                "nm" if "nm" in d else "softclip_len", "m2", "m1", "p1", "p2",
                "mate_start", "mate_covers_locus", "mate_base", "cigar")})


if __name__ == "__main__":
    main()