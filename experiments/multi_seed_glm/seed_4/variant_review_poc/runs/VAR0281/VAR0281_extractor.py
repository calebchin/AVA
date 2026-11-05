#!/usr/bin/env python
"""VAR0281 custom read-level inspection: baseline NM for REF reads, read lengths,
mate overlap, per-read mismatches near the locus, and end-of-read error context."""
import json, os, sys, statistics as st
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, POS0 = "chr10", 37507930, 37507929
REF, ALT = "C", "T"
out = {}

def collect(bam):
    reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            qpos = pr.query_position
            rec = dict(name=a.query_name, qpos=qpos, mapq=a.mapping_quality,
                       is_rev=a.is_reverse, ref_start=a.reference_start,
                       mate_start=(-1 if a.next_reference_start is None else a.next_reference_start),
                       ref_end=a.reference_end, query_len=a.query_length)
            if qpos is not None and a.query_sequence is not None:
                rec["base"] = a.query_sequence[qpos].upper()
                rec["bq"] = (int(a.query_qualities[qpos])
                             if a.query_qualities is not None else None)
                rec["end_dist"] = min(qpos, rec["query_len"] - 1 - qpos)
                # read-side context windows around the alt base
                seq, quals = a.query_sequence, a.query_qualities
                rec["ctx_seq"] = seq[max(0, qpos - 3):qpos + 4]
                rec["ctx_bq"] = [int(quals[i]) for i in range(max(0, qpos - 3),
                                                              min(len(seq), qpos + 4))]
                # positions on this read with mismatches vs ref? estimate via get_mismatched_bases
                try:
                    mm = a.get_mismatches() if hasattr(a, "get_mismatches") else None
                except Exception:
                    mm = None
                try:
                    mism = set()
                    # build aligned pairs to find mismatch positions relative to read
                    ap = a.get_aligned_pairs(with_seq=False)
                    pairs2 = a.get_aligned_pairs(with_seq=True)
                    for p in pairs2:
                        if p[0] is None or p[1] is None:
                            continue
                        if a.query_sequence[p[0]].upper() != "N":
                            mism.add(p[0])  # filled below only for mismatches
                    # simpler: mismatches via query/MD unavailable -> use NM tag only
                except Exception:
                    pass
                try:
                    rec["nm"] = int(a.get_tag("NM"))
                except KeyError:
                    rec["nm"] = None
            reads.append(rec)
    return reads

def ref_nm_stats(reads):
    nms = [r.get("nm") for r in reads if r.get("base") == REF and r.get("nm") is not None]
    return {
        "n": len(nms),
        "mean": round(float(st.mean(nms)), 3) if nms else None,
        "median": float(st.median(nms)) if nms else None,
        "dist": dict(sorted(Counter(nms).items())),
    }

for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    reads = collect(bam)
    ref = [r for r in reads if r.get("base") == REF]
    alt = [r for r in reads if r.get("base") == ALT]
    res = {
        "ref_nm": ref_nm_stats(reads),
        "ref_readlen": sorted(set(r["query_len"] for r in ref)),
        "ref_pos_offsets": {},  # offset (distance from start) -> base counts
        "ref_enddist_high_nm": None,
    }
    # for REF reads: distribution of offset-from-read-start of the locus, and
    # per-offset NM stats (to see whether high NM/low BQ is normal at a given end distance)
    by_off = {}
    for r in ref:
        if r["qpos"] is None:
            continue
        off = r["qpos"]
        by_off.setdefault(off, {"n": 0, "nm": [], "bq": []})
        by_off[off]["n"] += 1
        if r.get("nm") is not None:
            by_off[off]["nm"].append(r["nm"])
        if r.get("bq") is not None:
            by_off[off]["bq"].append(r["bq"])
    res["ref_by_enddist"] = {}
    for r_off in sorted(by_off):
        d = min(r_off, ref[0]["query_len"] - 1 - r_off) if ref else r_off
        grp = by_off[r_off]
        res["ref_by_enddist"][d] = {
            "n": grp["n"], "bq_med": (float(st.median(grp["bq"])) if grp["bq"] else None),
            "bq_lt20": sum(1 for b in grp["bq"] if b < 20),
            "nm_med": (float(st.median(grp["nm"])) if grp["nm"] else None),
            "nm_max": (max(grp["nm"]) if grp["nm"] else None),
            "nm_ge3": sum(1 for n in grp["nm"] if n >= 3),
        }
    # ALT read detail
    res["alt_detail"] = [dict(name=r["name"], base=r.get("base"), bq=r.get("bq"),
                              mapq=r["mapq"], strand=("-" if r["is_rev"] else "+"),
                              ref_start=r["ref_start"], mate_start=r["mate_start"],
                              ref_end=r["ref_end"], qpos=r.get("qpos"),
                              end_dist=r.get("end_dist"), nm=r.get("nm"),
                              ctx_seq=r.get("ctx_seq"), ctx_bq=r.get("ctx_bq"))
                         for r in alt]
    # ALT read names present more than once? (overlapping mates)
    res["alt_names_dup"] = [n for n, c in Counter(r["name"] for r in alt).items() if c > 1]
    # how many reads overall at the site are mates overlapping (pair of the alt reads)?
    # count ref reads at end_dist bands to compare NM behavior
    out[tag] = res
    bam.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0281/custom_evidence.json", "w") as fh:
    json.dump(out, fh, indent=2, default=str)

print(json.dumps(out, indent=2, default=str))