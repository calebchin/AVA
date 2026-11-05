#!/usr/bin/env python
"""VAR0160 addendum features (agent-written; derived ideas from shared extractor).
Uses bam.pileup(truncate=True) like the shared extractor (fetch-based coordinates
proved unreliable for get_aligned_pairs here). Adds REF-read NM/BQ baselines,
alt-read position-in-read fraction, and window base composition. Writes
evidence_addendum.json in the workdir.
"""
import sys, json, statistics, time

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS, REF, ALT = "chr4", 26774289, "C", "T"
POS0 = POS - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0160/evidence_addendum.json"


def pileup_column(opener, pos0, tries=10):
    last = None
    for i in range(tries):
        bam = None
        try:
            bam = opener()
            for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                                  max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
                if col.reference_pos == pos0:
                    return col.pileups
        except Exception as e:
            last = e
            sys.stderr.write(f"retry {i}: {type(e).__name__} {e}\n")
        finally:
            if bam is not None:
                try:
                    bam.close()
                except Exception:
                    pass
        time.sleep(5)
    if last:
        raise last
    return None


def analyze(name, opener):
    col = pileup_column(opener, POS0)
    rows = []
    for pr in (col or []):
        aln = pr.alignment
        qpos = pr.query_position
        base = bq = None
        if qpos is not None and aln.query_sequence is not None:
            base = aln.query_sequence[qpos].upper()
            if aln.query_qualities is not None:
                bq = int(aln.query_qualities[qpos])
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            nm = None
        rows.append(dict(base=base, bq=bq, nm=nm, mapq=int(aln.mapping_quality),
                         rev=bool(aln.is_reverse), qpos=qpos,
                         qlen=aln.query_length or None,
                         dup=bool(aln.is_duplicate), sec=bool(aln.is_secondary),
                         supp=bool(aln.is_supplementary)))
    prim = [r for r in rows if not (r["dup"] or r["sec"] or r["supp"] or r["qpos"] is None)]
    ref_r = [r for r in prim if r["base"] == REF]
    alt_r = [r for r in prim if r["base"] == ALT]

    def summ(v):
        if not v:
            return None
        return {"n": len(v), "mean": round(sum(v) / len(v), 2),
                "median": statistics.median(v), "max": max(v)}
    for r in alt_r:
        if r["qlen"]:
            r["pos_frac"] = round(r["qpos"] / (r["qlen"] - 1), 3)
    return {
        "sample": name,
        "primary_depth": len(prim),
        "ref_count": len(ref_r), "alt_count": len(alt_r),
        "ref_nm": summ([r["nm"] for r in ref_r if r["nm"] is not None]),
        "ref_nm_fwd": summ([r["nm"] for r in ref_r if r["nm"] is not None and not r["rev"]]),
        "ref_nm_rev": summ([r["nm"] for r in ref_r if r["nm"] is not None and r["rev"]]),
        "ref_bq_median": statistics.median([r["bq"] for r in ref_r if r["bq"] is not None]) if ref_r and any(r["bq"] is not None for r in ref_r) else None,
        "alt_detail": [{"strand": "-" if r["rev"] else "+", "bq": r["bq"], "mapq": r["mapq"],
                        "nm": r["nm"], "pos_frac": r.get("pos_frac")} for r in alt_r],
    }


def main():
    out = {"variant_id": "VAR0160",
           "addendum": [analyze("tumor", open_tumor), analyze("normal", open_normal)]}
    with open(OUT, "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()