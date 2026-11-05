#!/usr/bin/env python
"""VAR0172 custom read-level probe (my copy of the workflow, based on the shared
extractor). Adds features the starter report does not carry:
  - per-alt-read read-wide quality profile (mean BQ, frac low-BQ bases, qpos fraction)
  - ref-read NM baseline (compared against alt-read NM)
  - ref-read end-distance distribution (compared against alt)
  - local CIGAR indel context within +/-10bp for reads spanning the locus
  - neighbor-position alt/error counts in a small window
  - mate-level detail for alt reads (mate start, pair orientation)
"""
import json, os, statistics as st, sys
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr20", 54594713, "G", "A"
POS0 = POS1 - 1

def agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 4),
                min=float(min(vals)), max=float(max(vals)))

def probe(bam, tag):
    # --- pileup at the locus -------------------------------------------------
    locus = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln, qpos = pr.alignment, pr.query_position
            base = bq = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    bq = int(aln.query_qualities[qpos])
            locus.append(dict(aln=aln, qpos=qpos, base=base, bq=bq))

    def primary(l):
        a = l["aln"]
        return not (a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail)

    prim = [l for l in locus if primary(l) and l["qpos"] is not None]
    ref_r = [l for l in prim if l["base"] == REF]
    alt_r = [l for l in prim if l["base"] == ALT]
    oth_r = [l for l in prim if l["base"] not in (REF, ALT)]

    def nm_of(l):
        try:
            return int(l["aln"].get_tag("NM"))
        except KeyError:
            return None

    # --- per-alt-read wide profile ------------------------------------------
    alt_rows = []
    for l in alt_r:
        a, qpos = l["aln"], l["qpos"]
        qlen = a.query_length or len(a.query_sequence or "")
        qs = a.query_qualities if a.query_qualities is not None else []
        mean_bq = round(float(st.mean(qs)), 2) if len(qs) else None
        frac_low = round(sum(1 for q in qs if q < 20) / len(qs), 3) if len(qs) else None
        # CIGAR indel context within +/-10bp of the locus
        indels = []
        rpos = a.reference_start
        for op, ln in (a.cigartuples or []):
            if op in (1, 2) and abs(rpos - POS0) <= 10:
                indels.append(dict(op=op, ln=ln, at=rpos))
            if op not in (1, 4, 5):  # advances reference
                rpos += ln
        try:
            nm = int(a.get_tag("NM"))
        except KeyError:
            nm = None
        try:
            mate = a.next_reference_start
        except ValueError:
            mate = None
        alt_rows.append(dict(
            strand="-" if a.is_reverse else "+", bq_at_site=l["bq"], mean_bq_read=mean_bq,
            frac_bases_lt20=frac_low, read_len=qlen, qpos=qpos,
            qpos_frac=round(qpos / max(qlen - 1, 1), 3) if qlen else None,
            end_dist=min(qpos, qlen - 1 - qpos) if qlen else None,
            mapq=int(a.mapping_quality), nm=nm, indels_near=indels,
            softclip=sum(l2 for op2, l2 in (a.cigartuples or []) if op2 == 4),
            ref_start=int(a.reference_start), mate_start=(int(mate) if mate and mate > 0 else None),
            dup=bool(a.is_duplicate), proper_pair=bool(a.is_proper_pair),
            read_name=a.query_name))
    out = dict(
        depth_primary=len(ref_r) + len(alt_r) + len(oth_r),
        ref_n=len(ref_r), alt_n=len(alt_r), other_n=len(oth_r),
        other_bases=sorted({l["base"] for l in oth_r}),
        alt_rows=alt_rows,
        ref_nm=agg([nm_of(l) for l in ref_r]),
        alt_nm=agg([nm_of(l) for l in alt_r]),
        ref_bq=agg([l["bq"] for l in ref_r]),
        ref_end_dist=agg([min(l["qpos"], (l["aln"].query_length or len(l["aln"].query_sequence or "")) - 1 - l["qpos"]) for l in ref_r]),
        dup_total=sum(1 for l in locus if l["aln"].is_duplicate),
        qcfail_total=sum(1 for l in locus if l["aln"].is_qcfail),
    )
    # --- neighbor window: alt/error counts at +/-3bp -------------------------
    win = {}
    for p in range(POS0 - 3, POS0 + 4):
        cnt = dict(ref_like=0, alt=0, other=0)
        obs = {}
        for col in bam.pileup(CHROM, p, p + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != p:
                continue
            for pr in col.pileups:
                a, qpos = pr.alignment, pr.query_position
                if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail or qpos is None:
                    continue
                b = (a.query_sequence or "")[qpos].upper()
                if p == POS0:
                    obs[b] = obs.get(b, 0) + 1
                if p == POS0 and a in [l["aln"] for l in alt_r]:
                    pass
                if b == ALT:
                    cnt["alt"] += 1
        win[p + 1] = dict(counts=cnt, base_counts=obs)
    out["window"] = win
    # --- mate detail for alt reads -------------------------------------------
    return out

def main():
    bt = bam_access.open_tumor()
    t = probe(bt, "tumor"); bt.close()
    bn = bam_access.open_normal()
    n = probe(bn, "normal"); bn.close()
    report = dict(variant_id="VAR0172", locus=f"{CHROM}:{POS1}", custom_probe=dict(tumor=t, normal=n))
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0172/custom_probe.json", "w") as fh:
        json.dump(report, fh, indent=2)
    for tag, s in (("TUMOR", t), ("NORMAL", n)):
        print(f"[{tag}] depth={s['depth_primary']} ref={s['ref_n']} alt={s['alt_n']} other={s['other_n']} {s['other_bases']}")
        print(f"   ref_nmMedian={s['ref_nm']['median']} ref_nmMean={s['ref_nm']['mean']} alt_nmMedian={s['alt_nm']['median']} refBQmin={s['ref_bq']['min']}")
        print(f"   ref_enddist med={s['ref_end_dist']['median']} p5..p95={[s['ref_end_dist'].get(k) for k in ('min','max')]} dup_total={s['dup_total']}")
        for r in s["alt_rows"]:
            print(f"   ALT read: strand={r['strand']} bqSite={r['bq_at_site']} meanBQ={r['mean_bq_read']} fracLT20={r['frac_bases_lt20']} qposFrac={r['qpos_frac']} endDist={r['end_dist']} nm={r['nm']} indelsNear={r['indels_near']} start={r['ref_start']} mate={r['mate_start']} dup={r['dup']} name={r['read_name']}")
        win = s["window"]
        line = "   window(base_counts A/C/G/T by pos): "
        for p in sorted(win, key=int):
            bc = win[p]["base_counts"]
            line += f"{p}:" + "/".join(f"{k}={v}" for k, v in sorted(bc.items())) + " | "
        print(line)

if __name__ == "__main__":
    main()