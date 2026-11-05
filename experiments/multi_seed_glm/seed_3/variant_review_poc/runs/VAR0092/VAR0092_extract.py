#!/usr/bin/env python
"""Modified copy of extract_pileup_features.py for VAR0092 (blind adjudication).
Changes vs. shared script:
  - adds per-read detail for REF reads at the locus (BQ, MQ, NM, end_dist) so the
    alt-read signatures can be compared against a matched ref-read distribution
  - adds read length + full CIGAR for alt reads
  - adds number of additional mismatches within 25bp of the alt base in each alt read
  - adds alt base's immediate sequence context within each read (adjacent bases)
  - adds a small +/-3bp pileup look at local read quality around the alt base
Reads only the two alignment files via bam_access; no external data.
"""
import json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr11", 108864493, "G", "T"
POS0 = POS1 - 1

def softclip(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)

def collect(bam):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            qpos = pr.query_position
            r = dict(base=None, bq=None, mapq=int(a.mapping_quality),
                     rev=bool(a.is_reverse), qpos=qpos, ref_start=int(a.reference_start),
                     dup=a.is_duplicate, sec=a.is_secondary, supp=a.is_supplementary,
                     qcfail=a.is_qcfail, softclip=softclip(a), nm=None,
                     cig=aln_cig(a), readlen=a.query_length, name=a.query_name,
                     mate_ref=(None if a.next_reference_start is None else int(a.next_reference_start)))
            try:
                r["nm"] = int(a.get_tag("NM"))
            except KeyError:
                pass
            if qpos is not None and a.query_sequence is not None:
                qs = a.query_sequence
                r["base"] = qs[qpos].upper()
                if a.query_qualities is not None:
                    r["bq"] = int(a.query_qualities[qpos])
                r["qlen"] = len(qs)
                r["end_dist"] = min(qpos, len(qs) - 1 - qpos)
                # local read context around the variant base (up to 3 bp each side)
                ctx = qs[max(0, qpos - 2):qpos + 3]
                # count observed mismatches vs ref within +/-25bp using aligned pairs
                mm_near = 0
                try:
                    for q, ref_b, refp in a.get_aligned_pairs(with_seq=True):
                        if q is None or ref_b is None:
                            continue
                        if abs(refp - POS0) <= 25 and q != qpos:
                            if qs[q].upper() != ref_b.upper():
                                mm_near += 1
                except Exception:
                    pass
                r["mm_within_25bp"] = mm_near
                r["context"] = ctx
            out.append(r)
    return out

def aln_cig(a):
    if a.cigartuples is None:
        return None
    return "".join(("S" if op == 4 else "H" if op == 5 else "M" if op == 0 else
                    "I" if op == 1 else "D" if op == 2 else "N" if op == 3 else str(op)) + str(l)
                   for op, l in a.cigartuples)

def prim(r):
    return not (r["dup"] or r["sec"] or r["supp"] or r["qcfail"])

def main():
    res = {}
    for label, fn in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = fn()
        reads = collect(bam)
        bam.close()
        primr = [r for r in reads if prim(r) and r["qpos"] is not None]
        ref_r = [r for r in primr if r["base"] == REF]
        alt_r = [r for r in primr if r["base"] == ALT]
        oth = [r for r in primr if r["base"] not in (REF, ALT)]
        res[label] = dict(
            depth=len(primr), ref=len(ref_r), alt=len(alt_r), other=len(oth),
            other_bases=[r["base"] for r in oth],
            ref_bq=sorted([r["bq"] for r in ref_r]),
            ref_nm=sorted([r["nm"] for r in ref_r if r["nm"] is not None]),
            ref_nm_med=float(st.median([r["nm"] for r in ref_r if r["nm"] is not None])) if ref_r else None,
            ref_nm_lt3_over50=round(sum(1 for r in ref_r if (r["nm"] or 0) >= 3) / max(len(ref_r), 1), 3),
            ref_mapq_min=min(r["mapq"] for r in ref_r) if ref_r else None,
            alt_read_full=[
                dict(name=r["name"], rev=r["rev"], bq=r["bq"], mapq=r["mapq"], nm=r["nm"],
                     end_dist=r.get("end_dist"), qlen=r.get("qlen"), cig=r["cig"],
                     ref_start=r["ref_start"], mate_ref=r["mate_ref"],
                     context=r.get("context"), mm_near=r.get("mm_within_25bp"),
                     softclip=r["softclip"])
                for r in alt_r],
            ref_read_sample=[dict(name=r["name"], rev=r["rev"], bq=r["bq"], mapq=r["mapq"],
                                  nm=r["nm"], ref_start=r["ref_start"], qlen=r.get("qlen"))
                             for r in ref_r[:200]],
        )
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0092/VAR0092_custom_view.json", "w") as fh:
        json.dump(res, fh, indent=2)
    # console summary
    for label in ("tumor", "normal"):
        d = res[label]
        print(f"== {label}: depth={d['depth']} ref={d['ref']} alt={d['alt']} other={d['other']} {d['other_bases']}")
        nms = d["ref_nm"]
        if nms:
            print(f"   ref NM: med={st.median(nms)} mean={round(st.mean(nms),2)} dist={dict((k, nms.count(k)) for k in sorted(set(nms)))}")
            print(f"   ref NM>=3 fraction: {d['ref_nm_lt3_over50']}  ref MQ min={d['ref_mapq_min']}  ref BQ min={[r for r in d['ref_bq']][:5]}")
        for r in d["alt_read_full"]:
            print("   ALT", r["name"], "rev=%s" % r["rev"], "bq=%s" % r["bq"], "mq=%s" % r["mapq"],
                  "nm=%s" % r["nm"], "end_dist=%s" % r["end_dist"], "qlen=%s" % r["qlen"],
                  "mm_near25=%s" % r.get("mm_within_25bp"), "ctx=%s" % r.get("context"), "cig=%s" % r["cig"])

if __name__ == "__main__":
    main()