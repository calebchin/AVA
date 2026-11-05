#!/usr/bin/env python
"""VAR0237 fourth view (my workdir): exact per-position base composition over a
+-14bp window in tumor AND normal, plus per-position counts of the specific
co-mismatch alleles carried by the T-reads (29359263, 29359310, 29359346).
Uses the shared bam_access helper read-only.
"""
import json, sys, time
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM = "chr20"
POS1 = 29359345
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0237/VAR0237_bases.json"
HALF = 14


def retry(fn, tries=8, pause=10):
    last = None
    for attempt in range(1, tries + 1):
        try:
            return fn()
        except Exception as e:
            last = e
            print(f"[retry {attempt}/{tries}] {type(e).__name__}: {e}", file=sys.stderr)
            time.sleep(pause)
    raise last


def base_tally(bam, pos0):
    """Full base/strand tally at one position (primary, non-dup reads)."""
    def go():
        rows = []
        for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != pos0:
                continue
            for pr in col.pileups:
                a = pr.alignment
                if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                    continue
                if pr.query_position is None or a.query_sequence is None:
                    continue
                rows.append((a.query_sequence[pr.query_position].upper(), bool(a.is_reverse),
                             int(a.mapping_quality)))
        return rows
    return retry(go)


def window_tally(bam):
    out = {}
    for p in range(POS0 - HALF, POS0 + HALF + 1):
        rows = base_tally(bam, p)
        c = Counter(b for b, _, _ in rows)
        fwd = Counter(b for b, r, _ in rows if not r)
        out[p + 1] = dict(depth=len(rows), bases=dict(c), fwd=dict(fwd),
                          rev={b: n - fwd.get(b, 0) for b, n in c.items()})
    return out


def main():
    out = dict(window_bp=HALF)
    bt = bam_access.open_tumor()
    out["tumor"] = window_tally(bt)
    bt.close()
    bn = bam_access.open_normal()
    out["normal"] = window_tally(bn)
    bn.close()
    with open(OUT, "w") as fh:
        json.dump(out, fh, indent=2)
    for sample in ("tumor", "normal"):
        print(f"--- {sample} ---")
        print("pos      depth  bases(fwd/rev)")
        for p, d in out[sample].items():
            bs = ", ".join(f"{b}:{v}({d['fwd'].get(b,0)}/{d['rev'].get(b,0)})" for b, v in sorted(d["bases"].items()))
            print(f"{p}  {d['depth']:4d}   {bs}")


if __name__ == "__main__":
    main()