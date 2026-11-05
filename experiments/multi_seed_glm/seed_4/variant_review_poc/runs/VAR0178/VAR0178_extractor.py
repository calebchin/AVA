#!/usr/bin/env python
"""Modified extractor for VAR0178 (chr3:18745244 C>A).

Changes vs shared script:
 - computes NM distribution for REF reads (tumor) for baseline comparison
 - records which read end the alt base is near (5' vs 3' end) and paired-end
   mate flags (read1/read2) for alt and ref reads
 - records the +/-3bp base context of the alt base in each alt read
 - records insert size of alt reads (fragment family check)
 - records per-read details for ALL reads within 30bp-of-end window
"""
import argparse, json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access


def softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def get_nm(aln):
    try:
        return int(aln.get_tag("NM"))
    except KeyError:
        return None


def profile(bam, chrom, pos1, ref, alt):
    pos0 = pos1 - 1
    ref = ref.upper(); alt = alt.upper()
    rows = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = bq = end_dist = end5_or_3 = None
            context = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                qs = aln.query_qualities
                if qs is not None:
                    bq = int(qs[qpos])
                qlen = aln.query_length or len(aln.query_sequence)
                end_dist = min(qpos, qlen - 1 - qpos)
                # which read end: query coords are forward-reference orientation;
                # for reverse-strand reads, qpos counts from the read's 5' end is reversed
                left_end = qpos <= 9
                right_end = (qlen - 1 - qpos) <= 9
                if left_end and not right_end:
                    end5_or_3 = "left10" if not aln.is_reverse else "left10(read-right)"
                elif right_end and not left_end:
                    end5_or_3 = "right10" if not aln.is_reverse else "right10(read-right)"
                elif left_end and right_end:
                    end5_or_3 = "both"
                else:
                    end5_or_3 = "internal"
                s = aln.query_sequence
                context = s[max(0, qpos - 3):qpos] + "[" + s[qpos] + "]" + s[qpos + 1:qpos + 4]
            try:
                ins = aln.infer_insert_size()
            except Exception:
                ins = None
            rows.append(dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                             rev=bool(aln.is_reverse), end_dist=end_dist,
                             end_zone=end5_or_3, context=context, nm=get_nm(aln),
                             softclip=softclip_len(aln),
                             dup=bool(aln.is_duplicate), sec=bool(aln.is_secondary),
                             supp=bool(aln.is_supplementary),
                             read1=bool(aln.is_read1), read2=bool(aln.is_read2),
                             ref_start=int(aln.reference_start),
                             insert=ins, qpos=qpos,
                             skip=(qpos is None)))
    prim = [r for r in rows if not (r["sec"] or r["supp"] or r["dup"]) and not r["skip"]]
    ref_reads = [r for r in prim if r["base"] == ref]
    alt_reads = [r for r in prim if r["base"] == alt]
    oth = [r for r in prim if r["base"] not in (ref, alt)]

    def summarize(reads):
        nms = [r["nm"] for r in reads if r["nm"] is not None]
        return dict(n=len(reads), nm_mean=round(st.mean(nms), 2) if nms else None,
                    nm_median=st.median(nms) if nms else None,
                    nm_hist={k: nms.count(k) for k in sorted(set(nms))},
                    bq_median=st.median([r["bq"] for r in reads]) if reads else None,
                    read2_frac=round(sum(1 for r in reads if r["read2"]) / len(reads), 3) if reads else None,
                    insert_mean=round(st.mean([r["insert"] for r in reads if r["insert"]]), 1)
                    if reads and any(r["insert"] for r in reads) else None)
    out = dict(total=len(rows), primary=len(prim),
               ref_sum=summarize(ref_reads), alt_sum=summarize(alt_reads),
               other_bases={r["base"]: 1 for r in oth})
    out["alt_rows"] = alt_reads
    out["ref_nm_hist"] = summarize(ref_reads)["nm_hist"]
    out["alt_end_zones"] = [r["end_zone"] for r in alt_reads]
    out["alt_contexts"] = [r["context"] for r in alt_reads]
    # neighbor-position check: base composition at pos-1 and pos+1 (context of locus)
    return out


def neighbor_context(bam, chrom, pos1):
    """Look at +/- 5bp windows: any nearby common base changes (possible misalignment
    or paralog tell)."""
    pos0 = pos1 - 1
    counts = {}
    lo, hi = pos0 - 5, pos0 + 5
    for col in bam.pileup(chrom, lo, hi, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if lo <= p < hi and p != pos0:
            c = {}
            for pr in col.pileups:
                a = pr.alignment
                if a.is_duplicate or a.is_secondary or a.is_supplementary:
                    continue
                if pr.query_position is None or a.query_sequence is None:
                    continue
                b = a.query_sequence[pr.query_position].upper()
                c[b] = c.get(b, 0) + 1
            counts[p + 1] = c
    return counts


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()
    report = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}")
    bt = bam_access.open_tumor()
    report["tumor"] = profile(bt, a.chrom, a.pos, a.ref, a.alt)
    report["tumor_neighbors"] = neighbor_context(bt, a.chrom, a.pos)
    bn = bam_access.open_normal()
    report["normal"] = profile(bn, a.chrom, a.pos, a.ref, a.alt)
    report["normal_neighbors"] = neighbor_context(bn, a.chrom, a.pos)
    bt.close(); bn.close()
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)
    t = report["tumor"]
    print("TUMOR ref:", json.dumps(t["ref_sum"]))
    print("TUMOR alt:", json.dumps(t["alt_sum"]))
    print("TUMOR alt_rows:", json.dumps(t["alt_rows"], indent=1))
    print("TUMOR alt_end_zones:", t["alt_end_zones"])
    print("TUMOR alt_contexts:", t["alt_contexts"])
    print("TUMOR neighbors:", json.dumps(report["tumor_neighbors"]))
    n = report["normal"]
    print("NORMAL ref:", json.dumps(n["ref_sum"]))
    print("NORMAL neighbors:", json.dumps(report["normal_neighbors"]))


if __name__ == "__main__":
    main()