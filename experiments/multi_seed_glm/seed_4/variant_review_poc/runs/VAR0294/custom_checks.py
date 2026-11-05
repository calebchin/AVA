import sys, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

POS0 = 24192915 - 1
CHROM = "chr22"

def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    out = {}

    for name, bam in (("tumor", bt), ("normal", bn)):
        rows = []
        for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != POS0:
                continue
            for pr in col.pileups:
                a = pr.alignment
                if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                    continue
                if pr.query_position is None or a.query_sequence is None:
                    continue
                qpos = pr.query_position
                qlen = a.query_length or len(a.query_sequence)
                rows.append(dict(
                    qname=a.query_name[:24], rev=a.is_reverse, base=a.query_sequence[qpos].upper(),
                    bq=int(a.query_qualities[qpos]) if a.query_qualities is not None else -1,
                    mq=a.mapping_quality, start=int(a.reference_start),
                    end_dist=min(qpos, qlen - 1 - qpos),
                    nm=a.get_tag("NM") if a.has_tag("NM") else None,
                    mate_same=a.next_reference_start == a.reference_start,
                    insize=a.template_length))

        ref_r = [r for r in rows if r["base"] == "G"]
        alt_r = [r for r in rows if r["base"] == "T"]
        oth_r = [r for r in rows if r["base"] not in ("G", "T")]

        def agg(vals):
            vals = [v for v in vals if v is not None]
            return dict(n=len(vals), mean=round(float(st.mean(vals)), 3) if vals else None,
                        std=round(float(st.pstdev(vals)), 3) if len(vals) > 1 else None)

        out[name] = dict(
            depth=len(rows), ref=len(ref_r), alt=len(alt_r), other=len(oth_r),
            ref_nm=agg([r["nm"] for r in ref_r]), alt_nm=agg([r["nm"] for r in alt_r]),
            ref_mq=agg([r["mq"] for r in ref_r]), alt_mq=agg([r["mq"] for r in alt_r]),
            ref_enddist=agg([r["end_dist"] for r in ref_r]),
            alt_enddist=agg([r["end_dist"] for r in alt_r]),
            ref_bq=agg([r["bq"] for r in ref_r]),
            alt_bq=agg([r["bq"] for r in alt_r]),
            alt_starts=sorted(set(r["start"] for r in alt_r)),
            alt_insert=sorted({r["insize"] for r in alt_r}),
            other_detail=[(r["base"], r["bq"], r["mq"]) for r in oth_r],
            alt_table=alt_r[:20],
            ref_bq_lt20=len([r for r in ref_r if r["bq"] < 20]),
            ref_nm_ge4=len([r for r in ref_r if (r["nm"] or 0) >= 4]))
    print(json.dumps(out, indent=1, default=str))

main()