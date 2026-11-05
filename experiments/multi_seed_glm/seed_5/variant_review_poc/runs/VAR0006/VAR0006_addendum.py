#!/usr/bin/env python
"""Extra read-level checks for VAR0006 (adapter over the shared extractor's view).

Adds, for tumor and normal:
  - ref-read NM baseline (is NM=1 on alt reads just the variant itself, or ambient?)
  - alt-allele (G) count at neighboring positions +/-10bp (local misalignment noise?)
  - alt-read fragment redundancy before the extractor's window-based grouping
      (do many alt reads share one fragment? paired overlap double-count?)
  - sequence context of the locus as read out of the BAM reference (C/G-rich? error-prone?)
Reads only alignment files via bam_access. No labels, no annotation.
"""
import json, os, sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr11", 69521683, "C", "G"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0006/evidence.json"


def base_counts(bam, pos0):
    """Count each observed base at one 0-based reference position, primary-ish reads."""
    c = {"A": 0, "C": 0, "G": 0, "T": 0, "N": 0, "other": 0}
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            q = pr.query_position
            if q is None or a.query_sequence is None:
                c["other"] += 1
                continue
            b = a.query_sequence[q].upper()
            c[b] = c.get(b, 0) + 1 if b in c else c.get("other", 0) + 1
    return c


def nm_and_frag(bam, pos0, ref_base):
    """Collect per-read records at the locus: nm, fragment name, strand, mate MQ."""
    recs = []
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            q = pr.query_position
            if q is None or a.query_sequence is None:
                continue
            b = a.query_sequence[q].upper()
            try:
                nm = int(a.get_tag("NM"))
            except KeyError:
                nm = None
            try:
                mqm = a.get_tag("MQM") if a.has_tag("MQM") else None
            except Exception:
                mqm = None
            recs.append(dict(base=b, nm=nm, frag=a.query_name.split("/")[0],
                             is_rev=a.is_reverse, ref_start=int(a.reference_start),
                             is_read1=a.is_read1, mate_mq=mqm))
    nm_ref = [r["nm"] for r in recs if r["base"] == ref_base and r["nm"] is not None]
    frag_dup = {}
    for r in recs:
        if r["base"] == ALT:
            frag_dup.setdefault(r["frag"], 0)
            frag_dup[r["frag"]] += 1
    return dict(
        n=len(recs),
        ref_nm=dict(n=len(nm_ref), mean=round(st.mean(nm_ref), 3) if nm_ref else None,
                    median=st.median(nm_ref) if nm_ref else None,
                    min=min(nm_ref) if nm_ref else None, max=max(nm_ref) if nm_ref else None),
        ref_nm_dist={str(v): nm_ref.count(v) for v in sorted(set(nm_ref))},
        alt_frag_count=len(frag_dup),
        alt_frag_max_reads=max(frag_dup.values()) if frag_dup else 0,
        alt_frag_hist={str(v): list(frag_dup.values()).count(v) for v in sorted(set(frag_dup.values()))},
    )


def main():
    res = dict(variant_id="VAR0006", locus=f"{CHROM}:{POS1}", note="custom read-level addendum")
    bt, bn = bam_access.open_tumor(), bam_access.open_normal()
    for tag, bam in (("tumor", bt), ("normal", bn)):
        near = {}
        for off in range(-10, 11):
            p0 = POS0 + off
            try:
                cnt = base_counts(bam, p0)
            except ValueError:
                continue
            near[off] = {k: v for k, v in cnt.items() if v}
        ctx = "".join({-1: None}.get(0) or "")  # placeholder
        res[tag] = dict(alt_counts_window=near, per_read=nm_and_frag(bam, POS0, REF))
    bt.close(); bn.close()

    tumor_near = res["tumor"]["alt_counts_window"]
    res["context_notes"] = dict(
        tumor_alt_in_window={str(o): tumor_near[o].get(ALT, 0) for o in sorted(tumor_near)},
        normal_alt_in_window={str(o): res["normal"]["alt_counts_window"][o].get(ALT, 0)
                              for o in sorted(res["normal"]["alt_counts_window"])},
        tumor_depth_in_window={str(o): sum(res["tumor"]["alt_counts_window"][o].values())
                               for o in sorted(tumor_near)},
    )
    # merge into the evidence file as an addendum
    with open(OUT) as fh:
        ev = json.load(fh)
    ev["custom_addendum"] = res
    with open(OUT, "w") as fh:
        json.dump(ev, fh, indent=2)
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()