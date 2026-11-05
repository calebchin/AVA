#!/usr/bin/env python
"""Custom read-level probes for VAR0324 chr9:85626698 G>C (blind, no labels).

Probes added on top of the shared extractor output:
  A) ref-read vs alt-read mismatch (NM) burden within the SAME window -> is the
     elevated NM a property of the region, or specific to alt reads?
  B) window scan +/-25bp: per-position non-reference allele counts in tumor and
     normal -> is there a neighboring cluster of mismatches/indels (a common
     false-SNV cause), or does the alt allele stand alone?
  C) indel proximity: any CIGAR indels within the window on reads covering the site.
  D) read-length / context of the two end_dist=0 alt reads.
No labels, no external data; reads only via bam_access.
"""
import json, os, sys, statistics as st
from collections import defaultdict, Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr9", 85626698, "G", "C"
POS0 = POS1 - 1
W = 25  # window +/-25 bp

out = {"variant_id": "VAR0324", "locus": f"{CHROM}:{POS1} {REF}>{ALT}"}


def window_positions(bam):
    """Per-position pileup census over [POS0-W, POS0+W]."""
    per_pos = defaultdict(lambda: defaultdict(int))  # pos0 -> base -> n
    indels_near = defaultdict(int)  # pos0 (anchor) -> count of indel events
    n_read_at_site = 0
    for col in bam.pileup(CHROM, POS0 - W, POS0 + W + 1, truncate=False,
                          stepper="nofilter", max_depth=1000,
                          min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if p < POS0 - W or p > POS0 + W:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            qp = pr.query_position
            if qp is not None and aln.query_sequence is not None:
                per_pos[p][aln.query_sequence[qp].upper()] += 1
            else:
                per_pos[p]["<del/skip>"] += 1
            # indel detection relative to the site position
            if aln.cigartuples:
                r = aln.reference_start
                q = 0
                for op, ln in aln.cigartuples:
                    if op == 0:  # M/=
                        r += ln; q += ln
                    elif op in (1, 4):  # I, S
                        if r - 1 <= POS0 <= r:
                            pass
                        if op == 1 and abs(r - POS0) <= W:
                            indels_near[r] += 1
                        q += ln
                    elif op == 2:  # D
                        if abs(r - POS0) <= W:
                            indels_near[r] += 1
                        if r - 1 <= POS0 <= r + ln:
                            pass
                        r += ln
                    elif op in (5, 3):
                        break
    return per_pos, indels_near


def nm_in_window(bam):
    """NM tag (mismatches+indels) for reads covering the site, split by site allele."""
    ref_nm, alt_nm, other_nm = [], [], []
    lens = {"ref": [], "alt": [], "other": []}
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            qp = pr.query_position
            base = None
            if qp is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qp].upper()
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            if nm is None or aln.query_length is None:
                continue
            grp = "ref" if base == REF else ("alt" if base == ALT else "other")
            (locals()[grp + "_nm"] if grp != "other" else other_nm).append(nm)
            lens[grp].append(aln.query_length)
    return {"ref": list(zip(ref_nm, lens["ref"])),
            "alt": list(zip(alt_nm, lens["alt"])),
            "other": list(zip(other_nm, lens["other"]))}


def summarize(tagged):
    res = {}
    for grp, pairs in tagged.items():
        nms = [nm for nm, _ in pairs]
        ln = [l for _, l in pairs]
        d = {"n": len(nms)}
        if nms:
            d.update(nm_median=st.median(nms), nm_mean=round(st.mean(nms), 2),
                     nm_min=min(nms), nm_max=max(nms),
                     nm_per_100bp_mean=round(100.0 * st.mean(nms) / st.mean(ln), 2))
        res[grp] = d
    return res


for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    try:
        rec = {}
        per_pos, indels = window_positions(bam)
        # non-reference non-window-anchor allele census across window
        nonsyn = {}
        for p in sorted(per_pos):
            c = per_pos[p]
            tot = sum(v for k, v in c.items() if k not in ("<del/skip>",))
            non = {k: v for k, v in c.items() if k not in (REF, "<del/skip>") and tot and v / max(tot, 1) > 0.10}
            if non and not (p == POS0):
                nonsyn[p + 1] = {k: f"{v}/{tot}" for k, v in non.items()}
        rec["window_nonref_alleles_gt10pct"] = nonsyn
        rec["indel_events_within_window"] = {str(k + 1): v for k, v in sorted(indels.items())}
        rec["nm_by_allele_at_site"] = summarize(nm_in_window(bam))
        site = per_pos.get(POS0, {})
        rec["site_census"] = dict(site)
        out[name] = rec
    finally:
        bam.close()

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "custom_probe.json"), "w") as fh:
    json.dump(out, fh, indent=2)
print(json.dumps(out, indent=2))