#!/usr/bin/env python
"""VAR0237 extra read-level views (my own copy, in my workdir).

Uses the shared bam_access helper (read-only import) to answer questions the
base extractor leaves open:
  1. Do REF reads at the same locus also carry the low MQ / high NM seen on the
     6 alt reads? (locus property vs alt-specific misalignment)
  2. Per-read NM and base-quality of the actual mismatch profile of alt reads.
  3. Neighboring-context: alt-like (T) counts in a small flanking window, to see
     whether nearby positions show correlated mismatches (missegregation of a
     misaligned read block).
Reads are filtered the same way the base extractor filters primaries.
"""
import json, statistics as st, sys, time

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM = "chr20"
POS0 = 29359345 - 1          # 0-based target
POS1 = 29359345
REF, ALT = "G", "T"
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0237/VAR0237_extra.json"

FLANK = 6                     # +/- bp context window


def get_tag(aln, tag):
    try:
        return int(aln.get_tag(tag))
    except KeyError:
        return None


def profile(bam, chrom, pos0, tries=8, pause=10):
    """Column-profile at pos0 exactly like the base extractor, plus ref-side NM/MQ
    detail and flanking-window alt counts."""
    last_err = None
    for attempt in range(1, tries + 1):
        try:
            rows = []
            for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                                  max_depth=1_000_000, min_base_quality=0,
                                  ignore_overlaps=False):
                if col.reference_pos != pos0:
                    continue
                for pr in col.pileups:
                    aln = pr.alignment
                    qpos = pr.query_position
                    if qpos is None or aln.query_sequence is None:
                        continue
                    if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                        continue
                    base = aln.query_sequence[qpos].upper()
                    bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
                    rows.append(dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                                     nm=get_tag(aln, "NM"), rev=bool(aln.is_reverse),
                                     ref_start=int(aln.reference_start),
                                     qname=aln.query_name))
            return rows
        except Exception as e:
            last_err = e
            print(f"[retry {attempt}/{tries}] pileup failed: {e}", file=sys.stderr)
            time.sleep(pause)
    raise last_err


def flank_profile(bam, chrom, center0, half=FLANK, tries=8, pause=10):
    """Per-position (center-half .. center+half) ref/alt counts; retries whole block
    after a network hiccup."""
    last_err = None
    for attempt in range(1, tries + 1):
        per_pos = {}
        try:
            for p in range(center0 - half, center0 + half + 1):
                rows = profile(bam, chrom, p, tries=2, pause=5)
                g = sum(1 for r in rows if r["base"] == REF)
                t = sum(1 for r in rows if r["base"] == ALT)
                other = len([r for r in rows if r["base"] not in (REF, ALT)])
                per_pos[p + 1] = dict(ref=g, alt=t, other=other, depth=len(rows))
            return per_pos
        except Exception as e:
            last_err = e
            print(f"[retry {attempt}/{tries}] flank failed: {e}", file=sys.stderr)
            time.sleep(pause)
    raise last_err


def summarize(tag, rows, ref=REF, alt=ALT):
    ref_r = [r for r in rows if r["base"] == ref]
    alt_r = [r for r in rows if r["base"] == alt]
    oth_r = [r for r in rows if r["base"] not in (ref, alt)]

    def agg(vals):
        vals = [v for v in vals if v is not None]
        if not vals:
            return None
        return dict(n=len(vals), mean=round(float(st.mean(vals)), 2),
                    median=round(float(st.median(vals)), 2),
                    min=min(vals), max=max(vals))
    out = dict(tag=tag, n=len(rows), ref=len(ref_r), alt=len(alt_r), other=len(oth_r),
               ref_mapq=agg([r["mapq"] for r in ref_r]),
               alt_mapq=agg([r["mapq"] for r in alt_r]),
               ref_nm=agg([r["nm"] for r in ref_r]),
               alt_nm=agg([r["nm"] for r in alt_r]),
               other_nm=agg([r["nm"] for r in oth_r]),
               ref_bq=agg([r["bq"] for r in ref_r]),
               other_bases={b: sum(1 for r in oth_r if r["base"] == b) for b in
                            {r["base"] for r in oth_r}},
               alt_rows=[dict(bq=r["bq"], mapq=r["mapq"], nm=r["nm"], rev=r["rev"],
                              ref_start=r["ref_start"], qname=r["qname"]) for r in alt_r])
    return out


def main():
    report = dict(locus=f"{CHROM}:{POS1}", flanking_bp=FLANK)
    bt = bam_access.open_tumor()
    rows = profile(bt, CHROM, POS0)
    report["tumor_site"] = summarize("tumor", rows)
    report["tumor_flank"] = flank_profile(bt, CHROM, POS0)
    bt.close()
    bn = bam_access.open_normal()
    nrow = profile(bn, CHROM, POS0)
    report["normal_site"] = summarize("normal", nrow)
    bn.close()
    with open(OUT, "w") as fh:
        json.dump(report, fh, indent=2)
    print(json.dumps({k: v for k, v in report.items() if "flank" not in k}, indent=2)[:4000])


if __name__ == "__main__":
    main()