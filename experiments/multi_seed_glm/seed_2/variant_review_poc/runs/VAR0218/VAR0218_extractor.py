#!/usr/bin/env python
"""VAR0218 custom follow-up extractor (copy of shared script, extended).

Changes vs the shared scripts/extract_pileup_features.py:
  1. Also profiles the REF reads at the site (NM distribution, end-dist distribution,
     BQ distribution) so the alt-read NM=3-7 burden can be judged against locus baseline.
  2. Records read length (query_length) for every read at the site, so the
     end-distance values can be interpreted against actual read length
     (100% of alts "within 30bp of end" is only meaningful relative to read length).
  3. For alt reads, records the observed base at the 2 flanking positions (pos-1, pos+1)
     and the count of mismatches those reads carry at pos-2..pos+2 (neighbor-context check).
  4. Scans a +/-60bp window around the site and counts non-reference mismatches per
     position (weighted by BQ>=20, primary non-dup reads only) to see if the locus sits
     in a locally noisy/error-prone stretch.
  5. For alt reads, groups by (ref_start, mate_start, template) to check whether the 5
     alt reads come from truly independent fragments.
Write ONLY to the run directory.
"""
import json, os, sys, statistics as st
from collections import Counter, defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr1", 17845756, "A", "G"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0218/evidence_custom.json"


def agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return {"n": 0}
    return {"n": len(vals), "mean": round(float(st.mean(vals)), 3),
            "median": round(float(st.median(vals)), 3),
            "min": float(min(vals)), "max": float(max(vals))}


def site_reads(bam):
    """All reads overlapping POS0 with their base at the site."""
    reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            qpos = pr.query_position
            r = dict(name=a.query_name, qpos=qpos,
                     ref_start=int(a.reference_start), ref_end=int(a.reference_end),
                     next_ref_start=int(a.next_reference_start) if a.next_reference_start >= 0 else None,
                     mapq=int(a.mapping_quality), is_rev=bool(a.is_reverse),
                     is_dup=bool(a.is_duplicate), is_sec=bool(a.is_secondary),
                     is_supp=bool(a.is_supplementary), is_qcfail=bool(a.is_qcfail),
                     length=a.query_length)
            if qpos is not None and a.query_sequence is not None:
                r["base"] = a.query_sequence[qpos].upper()
                r["bq"] = int(a.query_qualities[qpos]) if a.query_qualities is not None else None
                r["end_dist"] = min(qpos, r["length"] - 1 - qpos)
                try:
                    r["nm"] = int(a.get_tag("NM"))
                except KeyError:
                    r["nm"] = None
                # neighbor bases at pos-2..pos+2 observed by this read
                nbs = {}
                span = set(a.get_reference_positions())
                for off in (-2, -1, 1, 2):
                    p = POS0 + off
                    if p in span:
                        i = a.get_reference_positions().index(p)
                        nbs[off] = (a.query_sequence[i].upper(),
                                    int(a.query_qualities[i]) if a.query_qualities is not None else None)
                r["neighbors"] = nbs
            else:
                r["base"] = None
            reads.append(r)
    return reads


def window_mismatches(bam, half=60):
    """Per-position mismatch counts in [POS-half, POS+half], primary non-dup reads, BQ>=20."""
    win_lo, win_hi = POS1 - half, POS1 + half
    counts = defaultdict(lambda: [0, 0])  # pos0 -> [mismatch, covered]
    for col in bam.pileup(CHROM, win_lo - 1, win_hi, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p0 = col.reference_pos
        obs = Counter()
        for pr in col.pileups:
            a = pr.alignment
            if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
                continue
            if pr.query_position is None:
                continue
            obs[pr.alignment.query_sequence[pr.query_position].upper()] += 1
        if not obs:
            continue
        cons, _ = obs.most_common(1)[0]
        for pr in col.pileups:
            a = pr.alignment
            if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None:
                continue
            b = a.query_sequence[qp].upper()
            bq = int(a.query_qualities[qp]) if a.query_qualities is not None else 0
            counts[p0][1] += 1
            if b != cons and bq >= 20:
                counts[p0][0] += 1
    return {str(p0 + 1): dict(mism=c[0], cov=c[1])
            for p0, c in sorted(counts.items())
            if c[0] > 0 and abs(p0 - POS0) <= half}


report = {"variant_id": "VAR0218", "locus": f"{CHROM}:{POS1}", "change": f"{REF}>{ALT}"}

for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    reads = site_reads(bam)
    win = window_mismatches(bam)
    bam.close()
    prim = [r for r in reads if not (r["is_sec"] or r["is_supp"] or r["is_dup"] or r["is_qcfail"])]
    ref_r = [r for r in prim if r.get("base") == REF]
    alt_r = [r for r in prim if r.get("base") == ALT]
    rep = dict(
        depth=len(prim), n_ref=len(ref_r), n_alt=len(alt_r),
        read_lengths=agg([r["length"] for r in prim]),
        ref_nm=agg([r.get("nm") for r in ref_r]),
        ref_end_dist=agg([r.get("end_dist") for r in ref_r]),
        ref_bq=agg([r.get("bq") for r in ref_r]),
        alt_nm=agg([r.get("nm") for r in alt_r]),
        alt_end_dist=agg([r.get("end_dist") for r in alt_r]),
        alt_bq=agg([r.get("bq") for r in alt_r]),
        alt_len=agg([r.get("length") for r in alt_r]),
        window_mismatch_positions=win,
        n_window_positions_with_mismatch=len(win),
    )
    # fragment independence among alt reads: (ref_start, mate_start) template keys
    tmpls = defaultdict(int)
    for r in alt_r:
        tmpls[(r["ref_start"], r["next_ref_start"], r["is_rev"])] += 1
    rep["alt_templates"] = {"n_distinct": len(tmpls),
                            "n_reads": len(alt_r),
                            "groups": [{"ref_start": k[0], "mate_start": k[1], "strand": "+" if not k[2] else "-",
                                        "n": v} for k, v in sorted(tmpls.items())]}
    rep["alt_read_detail"] = [
        dict(name=r["name"], ref_start=r["ref_start"], ref_end=r["ref_end"], len=r["length"],
             strand="-" if r["is_rev"] else "+", bq=r.get("bq"), mapq=r["mapq"],
             end_dist=r.get("end_dist"), nm=r.get("nm"), dup=r["is_dup"],
             neighbors={str(k): v for k, v in r.get("neighbors", {}).items()})
        for r in alt_r]
    report[tag] = rep

with open(OUT, "w") as fh:
    json.dump(report, fh, indent=2)

for tag in ("tumor", "normal"):
    r = report[tag]
    print(f"[{tag}] depth={r['depth']} ref={r['n_ref']} alt={r['n_alt']}")
    print(f"   read_len={r['read_lengths']}  refNM={r['ref_nm']}  refEndDist={r['ref_end_dist']}  altNM={r['alt_nm']}  altEndDist={r['alt_end_dist']}")
    print(f"   alt_len={r['alt_len']} alt_bq={r['alt_bq']}")
    print(f"   alt_templates: {r['alt_templates']['n_distinct']} distinct / {r['alt_templates']['n_reads']} reads")
    for g in r["alt_templates"]["groups"]:
        print("      ", g)
    print(f"   window mismatch positions (BQ>=20 vs local consensus): {r['n_window_positions_with_mismatch']}")
    print("      ", r["window_mismatch_positions"])
    for d in r["alt_read_detail"]:
        print("      ALT read:", d)