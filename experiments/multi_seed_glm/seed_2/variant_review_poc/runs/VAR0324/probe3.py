#!/usr/bin/env python
"""Probe 3 for VAR0324: per-position single pileups + MD-tag mismatch map.

These https BAMs reject multi-column/seeks (region fetch, wide pileup), but
single-position pileup works. So the window +/-25bp around chr9:85626698 is
walked as one narrow pileup per column; covering reads are deduped by name and
compared to the REFERENCE via their MD tag (no FASTA, no labels).
"""
import json, os, sys, statistics as st
from collections import defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr9", 85626698, "G", "C"
POS0 = POS1 - 1
W = 25

out = {"variant_id": "VAR0324", "locus": f"{CHROM}:{POS1} {REF}>{ALT}", "method": "per-position pileup + MD tags"}


def md_mismatch_positions(cigartuples, md, ref_start):
    mm, indels = [], []  # mm: 0-based ref pos; indels: (anchor1, op, len)
    if not cigartuples or md is None:
        return mm, indels
    md = md.upper()
    i = 0
    rpos = ref_start
    for op, ln in cigartuples:
        if op in (0, 7, 8):
            consumed = 0
            while consumed < ln and i < len(md):
                ch = md[i]
                if ch.isdigit():
                    j = i
                    while j < len(md) and md[j].isdigit():
                        j += 1
                    n = int(md[i:j])
                    step = min(n, ln - consumed)
                    rpos += step
                    consumed += step
                    if consumed < ln:
                        consumed += 0  # number was split by CIGAR block: drop rest defensively
                    i = j
                elif ch == "^":
                    j = i + 1
                    while j < len(md) and md[j].isalpha():
                        j += 1
                    rpos += (j - i - 1)
                    i = j
                else:  # mismatched base
                    mm.append(rpos)
                    rpos += 1
                    consumed += 1
                    i += 1
            rpos += max(0, ln - consumed)
        elif op == 1:
            indels.append((rpos + 1, "I", ln))
        elif op == 2:
            indels.append((rpos + 1, "D", ln))
            rpos += ln
        elif op == 3:
            rpos += ln
        # 4 S / 5 H: no reference advance
    return mm, indels


def site_base_from_col(pr):
    """query base at this column; None if deleted/skipped here."""
    qp = pr.query_position
    if qp is None or pr.alignment.query_sequence is None:
        return None
    return pr.alignment.query_sequence[qp].upper()


def probe(bam, sample, want_per_read):
    seen = {}
    for p0 in range(POS0 - W, POS0 + W + 1):
        for col in bam.pileup(CHROM, p0, p0 + 1, truncate=True, stepper="nofilter",
                              max_depth=100000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != p0:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                    continue
                ent = seen.setdefault(aln.query_name, {"aln": aln, "del_at_site": False})
                if p0 == POS0:
                    b = site_base_from_col(pr)
                    if b is None:
                        ent["del_at_site"] = True
                    else:
                        ent["site_base"] = b
    reads = [e["aln"] for e in seen.values()]
    sb = {n: e.get("site_base") for n, e in seen.items()}
    dels = [n for n, e in seen.items() if e["del_at_site"]]
    grp_of = {}
    for n, b in sb.items():
        if b is not None:
            grp_of[n] = "alt" if b == ALT else ("ref" if b == REF else "other")
    cover_at = defaultdict(int)
    mm_at = {"ref": defaultdict(int), "alt": defaultdict(int), "other": defaultdict(int)}
    indel_events = defaultdict(int)
    per_read = []
    for e in seen.values():
        aln = e["aln"]
        n_ = aln.query_name
        grp = grp_of.get(n_)
        for p0 in range(aln.reference_start, aln.reference_end or aln.reference_start):
            if POS0 - W <= p0 <= POS0 + W:
                cover_at[p0] += 1
        try:
            md = aln.get_tag("MD")
        except KeyError:
            md = None
        mm, ind = md_mismatch_positions(aln.cigartuples, md, aln.reference_start)
        for p0 in mm:
            if POS0 - W <= p0 <= POS0 + W and grp:
                mm_at[grp][p0] += 1
        for anchor, kind, ln2 in ind:
            if POS0 - W <= anchor - 1 <= POS0 + W:
                indel_events[f"{anchor}:{kind}{ln2}"] += 1
        if want_per_read and grp == "alt":
            per_read.append({"start1": aln.reference_start + 1,
                             "strand": "-" if aln.is_reverse else "+",
                             "qlen": aln.query_length,
                             "nm": aln.get_tag("NM") if aln.has_tag("NM") else None,
                             "mm_pos_1based_in_window": sorted(p + 1 for p in mm if POS0 - W <= p <= POS0 + W)})
    def nms(rset_names):
        vals = []
        for n in rset_names:
            aln = seen[n]["aln"]
            if aln.has_tag("NM"):
                vals.append(int(aln.get_tag("NM")))
        return {"n": len(vals), "median": (st.median(vals) if vals else None),
                "mean": (round(st.mean(vals), 2) if vals else None)}
    res = {"n_reads_window_dedup": len(reads),
           "n_by_site_allele": {g: sum(1 for n in seen if grp_of.get(n) == g) for g in ("ref", "alt", "other")},
           "n_del_skip_at_site": len(dels),
           "readlen_median": {g: (st.median([seen[n]["aln"].query_length for n in seen if grp_of.get(n) == g])
                                  if any(grp_of.get(n) == g for n in seen) else None)
                              for g in ("ref", "alt")},
           "nm_ref": nms([n for n in seen if grp_of.get(n) == "ref"]),
           "nm_alt": nms([n for n in seen if grp_of.get(n) == "alt"]),
           "indel_events_window": dict(indel_events),
           "mismatch_profile": {}}
    cov_by_grp = {}
    for g in ("ref", "alt"):
        names = [n for n in seen if grp_of.get(n) == g]
        c = defaultdict(int)
        for n in names:
            aln = seen[n]["aln"]
            for p0 in range(aln.reference_start, aln.reference_end or aln.reference_start):
                if POS0 - W <= p0 <= POS0 + W:
                    c[p0] += 1
        cov_by_grp[g] = c
    for p0 in range(POS0 - W, POS0 + W + 1):
        rec = {"cov": cover_at.get(p0, 0)}
        for g in ("ref", "alt"):
            mm_n = mm_at[g].get(p0, 0)
            rec[f"mm_{g}"] = mm_n
            covg = cov_by_grp[g].get(p0, 0)
            if covg:
                rec[f"frac_mm_{g}"] = round(mm_n / covg, 2)
        res["mismatch_profile"][p0 + 1] = rec
    if want_per_read:
        res["per_alt_read_mismatches"] = per_read
    return res


for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    try:
        out[name] = probe(bam, name, want_per_read=(name == "tumor"))
    finally:
        bam.close()

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "probe3.json"), "w") as fh:
    json.dump(out, fh, indent=2)
print("OK")