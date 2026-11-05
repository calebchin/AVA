#!/usr/bin/env python
"""VAR0336 custom comparator view (runs from my workspace, shared tools unmodified).

Adds ref-read comparator features the shared extractor lacks: per-class (ref/alt)
softclip and NM distributions, MAPQ>=30 fraction, read-length distribution,
and per-ref-start histograms for ref and alt reads in tumor and normal.
"""
import os, sys, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr7", 61025278, "G", "A"
POS0 = POS1 - 1


def _softclip_len(aln):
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
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None:
                out.append(dict(cls="del_skip")); continue
            base = (aln.query_sequence[qpos] or "N").upper()
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            cig = aln.cigartuples or []
            indel_ops = [(op, l) for op, l in cig if op in (1, 2)]
            out.append(dict(
                cls=("alt" if base == ALT else ("ref" if base == REF else "other")),
                bq=int(aln.query_qualities[qpos]) if aln.query_qualities else None,
                mapq=int(aln.mapping_quality),
                strand="-" if aln.is_reverse else "+",
                qpos=qpos, qlen=aln.query_length or None,
                softclip=_softclip_len(aln), nm=nm,
                ins=sum(l for op, l in indel_ops if op == 1),
                dele=sum(l for op, l in indel_ops if op == 2),
                cigar_first=cig[0] if cig else None, cigar_last=cig[-1] if cig else None,
                ref_start=int(aln.reference_start), mate_start=None if aln.mate_is_unmapped is True and not aln.is_paired else (aln.next_reference_start if aln.next_reference_id >= 0 else None),
                proper=aln.is_proper_pair,
            ))
    return out


def summarize(reads, name):
    alt = [r for r in reads if r["cls"] == "alt"]
    ref = [r for r in reads if r["cls"] == "ref"]
    def sc(r, k, d=None):
        v = [r2[k] for r2 in r if r2[k] is not None]
        if not v:
            return dict(n=0)
        return dict(n=len(v), mean=round(float(st.mean(v)), 2), median=round(float(st.median(v)), 2),
                    min=min(v), max=max(v))
    def frac(r, pred):
        return round(sum(1 for r2 in r if pred(r2)) / len(r), 3) if r else None
    starts = {}
    for key, grp in (("alt", alt), ("ref", ref)):
        c = {}
        for r2 in grp:
            c[r2["ref_start"]] = c.get(r2["ref_start"], 0) + 1
        starts[key] = sorted(c.items(), key=lambda kv: -kv[1])[:10]
    res = dict(
        n_ref=len(ref), n_alt=len(alt),
        mapq=dict(alt=sc(alt, "mapq"), ref=sc(ref, "mapq")),
        mapq_ge30_frac=dict(alt=frac(alt, lambda r: r["mapq"] >= 30), ref=frac(ref, lambda r: r["mapq"] >= 30)),
        softclip=dict(alt=sc(alt, "softclip"), ref=sc(ref, "softclip")),
        softclip_gt0_frac=dict(alt=frac(alt, lambda r: r["softclip"] > 0), ref=frac(ref, lambda r: r["softclip"] > 0)),
        nm=dict(alt=sc(alt, "nm"), ref=sc(ref, "nm")),
        readlen=dict(alt=sc(alt, "qlen"), ref=sc(ref, "qlen")),
        ins_sum=dict(alt=sum(r["ins"] for r in alt), ref=sum(r["ins"] for r in ref)),
        del_sum=dict(alt=sum(r["dele"] for r in alt), ref=sum(r["dele"] for r in ref)),
        proper_frac=dict(alt=frac(alt, lambda r: r["proper"]), ref=frac(ref, lambda r: r["proper"])),
        cigar_first_S_frac=dict(alt=frac(alt, lambda r: (r["cigar_first"] or (0,))[0] == 4), ref=frac(ref, lambda r: (r["cigar_first"] or (0,))[0] == 4)),
        cigar_last_S_frac=dict(alt=frac(alt, lambda r: (r["cigar_last"] or (0,))[0] == 4), ref=frac(ref, lambda r: (r["cigar_last"] or (0,))[0] == 4)),
        top_start_clusters=starts,
        qpos_distribution_alt={},
    )
    q = {}
    for r2 in alt:
        q[r2["qpos"]] = q.get(r2["qpos"], 0) + 1
    res["qpos_distribution_alt"] = dict(sorted(q.items()))
    res[name] = True
    return res


def main():
    report = {"locus": f"{CHROM}:{POS1}", "ref": REF, "alt": ALT}
    for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        reads = collect(bam)
        bam.close()
        report[name] = summarize(reads, name)
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0336/comparator.json", "w") as fh:
        json.dump(report, fh, indent=2)

    for name in ("tumor", "normal"):
        s = report[name]
        print(f"== {name} ==")
        for cls in ("alt", "ref"):
            print(f"  {cls}: n={s['n_ref'] if cls=='ref' else s['n_alt']} "
                  f"MQ med={s['mapq'][cls]['median']} ge30={s['mapq_ge30_frac'][cls]} "
                  f"SC med={s['softclip'][cls]['median']} SC>0={s['softclip_gt0_frac'][cls]} "
                  f"NM med={s['nm'][cls]['median']} ins={s['ins_sum'][cls]} del={s['del_sum'][cls]} "
                  f"proper={s['proper_frac'][cls]}")
        print(f"  alt top starts: {s['top_start_clusters']['alt']}")
        print(f"  ref top starts: {s['top_start_clusters']['ref']}")
        print(f"  alt qpos dist: {s['qpos_distribution_alt']}")


if __name__ == "__main__":
    main()