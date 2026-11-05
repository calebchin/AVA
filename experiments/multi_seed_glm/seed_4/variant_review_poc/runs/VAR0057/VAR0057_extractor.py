#!/usr/bin/env python
"""Modified feature extractor copy for VAR0057 (chr4:114651204 A>T), blind judgement.

Base: a copy of scripts/extract_pileup_features.py (unmodified on disk upstream).
Changes vs the shared copy:
  - emits the full shared feature record PLUS a "derived_extra" block with:
      * ref-read NM background histogram at the locus (tumor)
      * per-alt-supporting-read sequence/base-quality context over a 16bp window
        around the locus, so multi-base error clusters are visible
      * full read names for alt-supporting reads (distinctness check)
      * per-read support at nearby columns (reads with T at 201/203/204)
      * one-sided strand-binomial p
Output is written to both evidence.json (full record) and stdout summary.
All data comes only from the two alignment files via the read-only bam_access helper.
"""
import argparse, json, os, sys, statistics as st, math
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

SHARED = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts/extract_pileup_features.py"


def extra_views(bam_t, bam_n, chrom, pos1, ref, alt):
    pos0 = pos1 - 1
    W0 = list(range(pos0 - 8, pos0 + 8))  # 0-based, 1-based printed as d+1
    ref, alt = ref.upper(), alt.upper()
    bt = bam_t
    rows = []
    qlens = []
    for col in bt.pileup(chrom, W0[0], W0[-1] + 1, truncate=False, stepper="nofilter",
                         max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        d = col.reference_pos
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None:
                continue
            b = aln.query_sequence[pr.query_position].upper()
            if d == pos0:
                qlens.append(len(aln.query_sequence) if aln.query_sequence else None)
            name = aln.query_name
            r = next((x for x in rows if x["name"] == name and x["start"] == int(aln.reference_start)), None)
            if r is None:
                try:
                    nm = int(aln.get_tag("NM"))
                except KeyError:
                    nm = None
                r = dict(name=name, start=int(aln.reference_start),
                         strand=("-" if aln.is_reverse else "+"), mq=int(aln.mapping_quality),
                         nm=nm, qlen=len(aln.query_sequence) if aln.query_sequence else None,
                         bases={}, bqs={})
                rows.append(r)
            r["bases"][d] = b
            r["bqs"][d] = int(aln.query_qualities[pr.query_position]) if aln.query_qualities else None

    def show(rs):
        for r in rs:
            bs = "".join(r["bases"].get(d, "-") for d in W0)
            qs = "".join((str(r["bqs"].get(d)) if r["bqs"].get(d) is not None else ".") for d in W0)
            return (f'name={r["name"]} s={r["start"]} {r["strand"]} mq={r["mq"]} nm={r["nm"]} '
                    f'qlen={r["qlen"]} bases(1based {W0[0]+1}-{W0[-1]+1}): {bs}  bq:{qs}')
        return None

    nms_ref = [r["nm"] for r in rows if (r["bases"].get(pos0) == ref and r["nm"] is not None)]
    nm_hist = {str(i): sum(1 for v in nms_ref if v == i) for i in sorted(set(nms_ref))}
    alt_rows = [r for r in rows if r["bases"].get(pos0) == alt]
    # reads with a T (alt base) at the neighboring ref-A site too (error cluster check)
    extra = dict(
        locus_ref_read_nm_hist=dict(n=len(nms_ref), median=st.median(nms_ref) if nms_ref else None,
                                    max=max(nms_ref) if nms_ref else None, hist=nm_hist),
        locus_read_len_hist=({str(k): sum(1 for v in qlens if v == k) for k in sorted(set(x for x in qlens if x))}),
        alt_read_context=[show([r]) for r in alt_rows],
        alt_read_names=[r["name"] for r in alt_rows],
        reads_with_alt_base_at_neighbor_sites={
            f"{pos1-1}": sum(1 for r in alt_rows if False) or
            sum(1 for r in rows if r["bases"].get(pos0 - 1) == alt),
            f"{pos1-3}": sum(1 for r in rows if r["bases"].get(pos0 - 3) == alt),
            f"{pos1-2}": sum(1 for r in rows if r["bases"].get(pos0 - 2) == alt),
        },
        num_rows_seen_in_window=len(rows),
    )
    return extra


def main():
    # reuse the shared module's feature extraction verbatim by importing it
    import importlib.util
    spec = importlib.util.spec_from_file_location("shared_extractor", SHARED)
    shared = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(shared)  # module-level code only defines functions

    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int, help="1-based position")
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()

    report = dict(
        variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}", chrom=a.chrom, pos=a.pos,
        ref=a.ref.upper(), alt=a.alt.upper(), genome="GRCh38", coord="1-based",
        end_near_bp=shared.END_NEAR, end_near_sop_bp=shared.END_NEAR_SOP,
        samples=["tumor", "normal"],
        note=("Modified extractor copy: shared feature record per sample, plus "
              "derived_extra (ref-NM background, per-alt-read 16bp sequence/BQ "
              "context, read names, neighbor-site alt counts)."),
    )
    bt = bam_access.open_tumor()
    report["tumor"] = shared.profile_sample(bt, a.chrom, a.pos, a.ref, a.alt)
    bn = bam_access.open_normal()
    report["normal"] = shared.profile_sample(bn, a.chrom, a.pos, a.ref, a.alt)
    bn.close()
    report["somatic_check"] = dict(
        tumor_vaf=report["tumor"]["vaf_from_reads"], tumor_alt=report["tumor"]["alt_count"],
        normal_vaf=report["normal"]["vaf_from_reads"], normal_alt=report["normal"]["alt_count"],
        normal_depth=report["normal"]["primary_depth"])
    report["derived_extra"] = extra_views(bt, bn, a.chrom, a.pos, a.ref, a.alt)
    bt.close()

    t, n = report["tumor"], report["normal"]
    if t["alt_strand_fwd"] + t["alt_strand_rev"] > 0:
        one_sided = 1.0 / (2 ** (t["alt_strand_fwd"] + t["alt_strand_rev"]))
        report["derived_extra"]["strand_binomial_one_sided_p"] = one_sided
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)

    def line(tag, s):
        return (f"{tag} depth={s['primary_depth']} ref={s['ref_count']} alt={s['alt_count']} "
                f"vaf={s['vaf_from_reads']} strand(f/r)={s['alt_strand_fwd']}/{s['alt_strand_rev']} "
                f"SBp={s['strand_bias_fisher_p']} altBQ(med/min)={s['alt_baseq']['median']}/{s['alt_baseq']['min']} "
                f"BQ<20={s['alt_baseq_lt20']} altMQ(med)={s['alt_mapq']['median']} MQ0={s['alt_mapq0_count']} "
                f"nearEnd={s['alt_within_5bp_of_end']}/{s['alt_count']} NM(med/max)={s['alt_nm']['median']}/{s['alt_nm']['max']} "
                f"softclip={s['alt_softclipped_reads']} distinctStarts={s['alt_distinct_starts'] if 'alt_distinct_starts' in s else s['alt_distinct_fragment_starts']}/{s['alt_count']} "
                f"dup={s['alt_duplicate_reads']} sec/supp={s['alt_secondary_or_supp_reads']}")
    print(f"# {report['variant_id']} {report['locus']} {report['ref']}>{report['alt']} (full record: {a.out})")
    print(line("TUMOR ", report["tumor"]))
    print(line("NORMAL", report["normal"]))
    de = report["derived_extra"]
    print("# ref-read NM background:", json.dumps(de["locus_ref_read_nm_hist"]))
    print("# reads with alt base at neighbor sites (1-based):", json.dumps(de["reads_with_alt_base_at_neighbor_sites"]))
    print("# per-alt-read 16bp context:")
    for s in de["alt_read_context"]:
        print("   ", s)
    print("# strand binomial one-sided p:", report["derived_extra"].get("strand_binomial_one_sided_p"))


if __name__ == "__main__":
    main()