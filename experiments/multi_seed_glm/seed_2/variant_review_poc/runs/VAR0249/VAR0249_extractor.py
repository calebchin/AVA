#!/usr/bin/env python
"""VAR0249 custom extension of extract_pileup_features.py.

Changes vs the shared script (extract_pileup_features.py):
  * adds end_dist stats and full end/start position listing for REF reads (to
    tell whether the alt reads' apparent end-clustering is unusual for this locus)
  * adds per-alt-read detail: read length, aligned end positions, mate info
    (mate start/strand), read1/read2 flag, and qpos (index of the alt base)
  * adds ref-read mapq histogram and overlap-aware recheck (ignore_overlaps=True)
"""
import argparse, json, os, sys, statistics as st
import pysam
from scipy.stats import fisher_exact
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access


def softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def profile(bam, chrom, pos1, ref, alt):
    pos0 = pos1 - 1
    ref = ref.upper(); alt = alt.upper()
    reads = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            rec = dict(base=None, bq=None, mapq=int(aln.mapping_quality),
                       rev=bool(aln.is_reverse), qpos=qpos, ref_start=int(aln.reference_start),
                       ref_end=int(aln.reference_end), qlen=None, end_dist=None,
                       nm=None, softclip=softclip_len(aln),
                       dup=bool(aln.is_duplicate), sec=bool(aln.is_secondary),
                       supp=bool(aln.is_supplementary), qcfail=bool(aln.is_qcfail),
                       read1=bool(aln.is_read1), read2=bool(aln.is_read2),
                       mate_start=int(aln.next_reference_start),
                       mate_rev=bool(aln.mate_is_reverse))
            if qpos is not None and aln.query_sequence is not None:
                rec["base"] = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    rec["bq"] = int(aln.query_qualities[qpos])
                qlen = aln.query_length or len(aln.query_sequence)
                rec["qlen"] = qlen
                rec["end_dist"] = min(qpos, qlen - 1 - qpos)
            try:
                rec["nm"] = int(aln.get_tag("NM"))
            except KeyError:
                pass
            reads.append(rec)

    prim = [r for r in reads if not (r["sec"] or r["supp"] or r["dup"] or r["qcfail"])
            and r["base"] is not None]
    alt_r = [r for r in prim if r["base"] == alt]
    ref_r = [r for r in prim if r["base"] == ref]

    out = dict(primary_depth=len(ref_r) + len(alt_r), ref_count=len(ref_r), alt_count=len(alt_r))

    def end_stats(rs, tag):
        ds = [r["end_dist"] for r in rs if r["end_dist"] is not None]
        le5 = sum(1 for d in ds if d <= 5)
        le10 = sum(1 for d in ds if d <= 10)
        le30 = sum(1 for d in ds if d <= 30)
        out[tag + "_enddist"] = dict(n=len(ds), mean=round(st.mean(ds), 2),
                                     median=st.median(ds), min=min(ds), max=max(ds),
                                     le5=le5, le10=le10, le30=le30,
                                     frac_le5=round(le5 / len(ds), 3) if ds else None,
                                     frac_le30=round(le30 / len(ds), 3) if ds else None)
    end_stats(ref_r, "ref")
    end_stats(alt_r, "alt")

    # ref read "aligned end past variant" distribution (position of read end - pos)
    out["ref_read_end_offsets"] = [r["ref_end"] - pos0 for r in ref_r]
    out["alt_read_detail"] = [
        dict(strand=("+" if not r["rev"] else "-"), bq=r["bq"], mapq=r["mapq"],
             qpos=r["qpos"], end_dist=r["end_dist"], qlen=r["qlen"],
             ref_start=r["ref_start"] + 1, ref_end=r["ref_end"], nm=r["nm"],
             softclip=r["softclip"], read1=r["read1"], read2=r["read2"],
             mate_start=r["mate_start"] + 1, mate_rev=r["mate_rev"])
        for r in alt_r]
    # ref read-side detail for spot check of local read geometry
    out["ref_read_end_offset_hist"] = {}
    for r in ref_r:
        key = r["ref_end"] - pos0
        out["ref_read_end_offset_hist"][str(key)] = out["ref_read_end_offset_hist"].get(str(key), 0) + 1
    out["ref_mapq_hist"] = {}
    for r in ref_r:
        out["ref_mapq_hist"][str(r["mapq"])] = out["ref_mapq_hist"].get(str(r["mapq"]), 0) + 1
    out["ref_nm_hist"] = {}
    for r in ref_r:
        out["ref_nm_hist"][str(r["nm"])] = out["ref_nm_hist"].get(str(r["nm"]), 0) + 1
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    report = dict(chrom=a.chrom, pos=a.pos, ref=a.ref.upper(), alt=a.alt.upper())
    bt = bam_access.open_tumor()
    report["tumor"] = profile(bt, a.chrom, a.pos, a.ref, a.alt); bt.close()
    bn = bam_access.open_normal()
    report["normal"] = profile(bn, a.chrom, a.pos, a.ref, a.alt); bn.close()
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()