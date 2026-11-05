#!/usr/bin/env python
"""VAR0101 derived--feature addendum (my modified copy, run separately).

Based on the shared scripts/extract_pileup_features.py. Changes vs the shared script:
  - Adds REF-read NM/softclip/end-distance/mate stats alongside the alt-read stats,
    so alt-read burden can be compared to the local background at the same site.
  - Adds indel (I/D) counts within +/- 15 bp of the locus for alt reads.
  - Adds alt-read start/end coordinates and mate info for fragment overlap checks.
Reads only the alignment files via bam_access. No labels, no annotations.
"""
import json, os, sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr2", 241193889, "C", "T"
POS0 = POS1 - 1


def sc_len(a):
    return sum(l for op, l in (a.cigartuples or []) if op == 4)


def profile(bam, want_base):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            q = pr.query_position
            if q is None or a.query_sequence is None:
                continue
            base = a.query_sequence[q].upper()
            qlen = a.query_length or len(a.query_sequence)
            bq = int(a.query_qualities[q]) if a.query_qualities is not None else None
            try:
                nm = int(a.get_tag("NM"))
            except KeyError:
                nm = None
            # indels within +-15bp of the locus
            indels = 0
            refpos = a.reference_start
            for op, l in (a.cigartuples or []):
                if op in (0, 7, 8):
                    refpos += l
                elif op == 2:
                    if abs(refpos - POS0) <= 15:
                        indels += 1
                    refpos += l
                elif op == 1:
                    if abs(refpos - POS0) <= 15:
                        indels += 1
            rows.append(dict(
                base=base, bq=bq, mapq=int(a.mapping_quality),
                end_dist=min(q, qlen - 1 - q), nm=nm, softclip=sc_len(a),
                indels_15bp=indels, ref_start=int(a.reference_start), ref_end=int(a.reference_end),
                name=a.query_name,
            ))
    sel = [r for r in rows if r["base"] == want_base]
    def agg(vals):
        vals = [v for v in vals if v is not None]
        return dict(n=len(vals), mean=round(float(st.mean(vals)), 3) if vals else None,
                    median=round(float(st.median(vals)), 3) if vals else None,
                    min=float(min(vals)) if vals else None, max=float(max(vals)) if vals else None)
    return dict(count=len(sel),
                nm=agg([r["nm"] for r in sel]),
                softclip=agg([r["softclip"] for r in sel]),
                mapq=agg([r["mapq"] for r in sel]),
                baseq=agg([r["bq"] for r in sel]),
                end_dist=agg([r["end_dist"] for r in sel]),
                reads_with_indel_near=sum(1 for r in sel if r["indels_15bp"]),
                total_reads_at_site=len(rows),
                table=sel[:200])


def main():
    bt = bam_access.open_tumor()
    t = bt.fetch(CHROM, POS0, POS0 + 1)
    bt.close()
    out = {"locus": "chr2:241193889", "derived": "ref_vs_alt_read_burden"}
    # NOTE: ref/read burden computed per-base group from pileup (not fetch, which above
    # was only used to force a read)
    bt = bam_access.open_tumor()
    out["tumor_alt"] = profile(bt, ALT)
    out["tumor_ref"] = profile(bt, REF)
    bt.close()
    bn = bam_access.open_normal()
    out["normal_alt"] = profile(bn, ALT)
    bn.close()
    here = os.path.dirname(os.path.abspath(__file__))
    # merge into evidence.json without touching existing keys
    ev_path = os.path.join(here, "evidence.json")
    ev = json.load(open(ev_path))
    ev["derived_features_VAR0101"] = out
    with open(ev_path, "w") as fh:
        json.dump(ev, fh, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()