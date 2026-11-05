#!/usr/bin/env python
"""Probe 2 (revision) for VAR0324: column-pileup-driven MD mismatch map.

bga fetch() fails on these https BAMs (no random-access seek), but pileup()
columns work. So: iterate pileup columns over a +/-25bp window (truncate=False),
dedupe covering reads by name, then post-process each deduped read:
  - site base via CIGAR walk
  - per-read mismatch (vs reference) positions from the MD tag
  - CIGAR indel events
No reference FASTA, no labels, no external data.
"""
import json, os, sys, statistics as st
from collections import defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr9", 85626698, "G", "C"
POS0 = POS1 - 1
W = 25

out = {"variant_id": "VAR0324", "locus": f"{CHROM}:{POS1} {REF}>{ALT}"}


def md_mismatch_positions(cigartuples, md, ref_start):
    """Mismatch ref-positions (0-based) from the MD tag, handling indels in CIGAR.
    MD: digits = matches, [ACGTN] = mismatch, ^[ACGT]+ = deleted ref bases."""
    mm = []
    indels = []  # (refpos0_1based_anchor, "D"/"I", len)
    if not cigartuples or md is None:
        return mm, indels
    md = md.upper()
    i = 0
    rpos = ref_start
    for op, ln in cigartuples:
        if op in (0, 7, 8):  # aligned block
            if ln == 0:
                i = 0
            consumed = 0
            while consumed < ln:
                if i >= len(md):
                    break
                ch = md[i]
                if ch.isdigit():
                    j = i
                    while j < len(md) and md[j].isdigit():
                        j += 1
                    n = int(md[i:j])
                    step = min(n, ln - consumed)
                    rpos += step
                    consumed += step
                    if step == n:
                        i = j
                    else:
                        # block consumed; drop remainder of that MD number
                        rem = n - step
                        i = j if rem == 0 else None
                        if i is None:
                            # encode remaining as smaller number: just bail cleanly
                            break
                else:
                    if ch == "^":
                        j = i + 1
                        while j < len(md) and md[j].isalpha():
                            j += 1
                        dellen = j - i - 1
                        if rpos > POS0 + W:
                            break
                        rpos += dellen
                        i = j
                    else:
                        mm.append(rpos)
                        rpos += 1
                        consumed += 1
                        i += 1
            rpos += max(0, ln - consumed)
            if i >= len(md):
                pass
        elif op == 1:
            indels.append((rpos + 1, "I", ln))
        elif op == 2:
            indels.append((rpos + 1, "D", ln))
            rpos += ln
        elif op in (4, 5):
            if op == 4:
                pass  # soft: query only
        elif op == 3:
            rpos += ln
    return mm, indels


def site_base(aln):
    seq = aln.query_sequence or ""
    rpos = aln.reference_start
    qi = 0
    for op, ln in (aln.cigartuples or []):
        if op in (0, 7, 8):
            if rpos <= POS0 < rpos + ln:
                k = POS0 - rpos
                if qi + k < len(seq):
                    return seq[qi + k].upper()
                return None
            rpos += ln
            qi += ln
        elif op in (1, 4):
            qi += ln
        elif op == 2:
            if rpos <= POS0 < rpos + ln:
                return "<DEL>"
            rpos += ln
        elif op == 3:
            rpos += ln
    return None


def probe(bam, sample, want_per_read):
    seen = {}
    for col in bam.pileup(CHROM, POS0 - W, POS0 + W + 1, truncate=False,
                          stepper="nofilter", max_depth=1000,
                          min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            if aln.query_name not in seen:
                seen[aln.query_name] = aln
    reads = list(seen.values())
    site_alt = {"ref": [], "alt": []}
    cover_at = defaultdict(int)
    mm_at = {"ref": defaultdict(int), "alt": defaultdict(int)}
    indels = defaultdict(int)
    per_read = []
    for aln in reads:
        b = site_base(aln)
        grp = "alt" if b == ALT else ("ref" if b == REF else None)
        if grp:
            site_alt[grp].append(aln)
        try:
            md = aln.get_tag("MD")
        except KeyError:
            md = None
        mm, ind = md_mismatch_positions(aln.cigartuples, md, aln.reference_start)
        for p0 in range(aln.reference_start, aln.reference_end or aln.reference_start):
            if POS0 - W <= p0 <= POS0 + W:
                cover_at[p0] += 1
        for p0 in mm:
            if POS0 - W <= p0 <= POS0 + W and grp:
                mm_at[grp][p0] += 1
        for anchor, kind, ln2 in ind:
            if POS0 - W <= anchor - 1 <= POS0 + W:
                indels[f"{anchor}:{kind}{ln2}"] += 1
        if want_per_read and grp == "alt":
            per_read.append({"start1": aln.reference_start + 1,
                             "strand": "-" if aln.is_reverse else "+",
                             "qlen": aln.query_length,
                             "nm": aln.get_tag("NM") if aln.has_tag("NM") else None,
                             "mm_pos_1based": sorted(p + 1 for p in mm if POS0 - W <= p <= POS0 + W),
                             "site_base": b})
    def nms(rset):
        vals = [r.get_tag("NM") for r in rset if r.has_tag("NM")]
        return {"n": len(vals), "median": (st.median(vals) if vals else None),
                "mean": (round(st.mean(vals), 2) if vals else None)} if vals else {"n": 0}
    res = {"n_reads_window_dedup": len(reads),
           "n_read_by_site_allele": {"ref": len(site_alt["ref"]), "alt": len(site_alt["alt"])},
           "readlen_median": {"ref": (st.median([r.query_length for r in site_alt["ref"]]) if site_alt["ref"] else None),
                              "alt": (st.median([r.query_length for r in site_alt["alt"]]) if site_alt["alt"] else None)},
           "nm_ref": nms(site_alt["ref"]), "nm_alt": nms(site_alt["alt"]),
           "indels_window": dict(indels),
           "mismatch_profile": {}}
    for p0 in range(POS0 - W, POS0 + W + 1):
        rec = {"cov": cover_at.get(p0, 0),
               "mm_ref": mm_at["ref"].get(p0, 0), "mm_alt": mm_at["alt"].get(p0, 0)}
        if rec["cov"]:
            rec["frac_mm_ref"] = round(rec["mm_ref"] / max(1, rec["cov"])
                                       if sample == "normal" else
                                       rec["mm_ref"] / max(1, sum(1 for r in site_alt["ref"] if r.reference_start <= p0 < (r.reference_end or 0))), 2)
            rec["frac_mm_alt"] = (round(rec["mm_alt"] / max(1, sum(1 for r in site_alt["alt"] if r.reference_start <= p0 < (r.reference_end or 0))), 2)
                                  if sample == "tumor" else None)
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

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "probe2.json"), "w") as fh:
    json.dump(out, fh, indent=2)
print("OK")