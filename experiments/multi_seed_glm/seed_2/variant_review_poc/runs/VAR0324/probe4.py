#!/usr/bin/env python
"""Probe 4 for VAR0324: per-read cross-tab of the local haplotype structure.

For each deduped read overlapping the +/-25bp window:
  - carries 3bp deletion at ref 85626686? (from CIGAR)
  - allele at ref 85626698 (the candidate), at 85626681-85626695, and 85626699-85626723
  - NM tag, strand, start
Reference-allele reconstruction: reads with NM == 0 that span the site are
matched to the reference exactly, so their query bases give the reference bases
(only over their aligned span).
"""
import json, os, sys, statistics as st
from collections import defaultdict, Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, SITE = "chr9", 85626698, 85626698
POS0 = SITE - 1
LEFT, RIGHT = 85626660, 85626735  # 1-based inclusive span of interest

out = {"variant_id": "VAR0324", "locus": f"{CHROM}:{POS1}", "span": [LEFT, RIGHT]}


def ref_map_for_read(aln):
    """Walk CIGAR: yield mapping refpos0 -> query index for aligned (M) blocks."""
    rpos = aln.reference_start
    qi = 0
    m = {}
    for op, ln in (aln.cigartuples or []):
        if op in (0, 7, 8):
            for k in range(ln):
                m[rpos + k] = qi + k
            rpos += ln
            qi += ln
        elif op in (1, 4):
            qi += ln
        elif op == 2:
            rpos += ln
        elif op == 3:
            rpos += ln
    return m


def probe(bam):
    seen = {}
    for p0 in range(POS0 - 25, POS0 + 25 + 1):
        for col in bam.pileup(CHROM, p0, p0 + 1, truncate=True, stepper="nofilter",
                              max_depth=100000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != p0:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                    continue
                if aln.query_name not in seen:
                    seen[aln.query_name] = aln
    # reference reconstruction from NM==0 reads spanning the candidate site
    per_pos_ref_allele_votes = defaultdict(Counter)
    rows = []
    for aln in seen.values():
        seq = (aln.query_sequence or "").upper()
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            nm = None
        m = ref_map_for_read(aln)
        del_at_686 = any(op == 2 and aln.reference_start <= (rpos := 0) or False
                         for op, ln in (aln.cigartuples or []))  # replaced below
        cig = aln.cigartuples or []
        r = aln.reference_start
        del_pos = None
        indels = []
        for op, ln in cig:
            if op in (0, 7, 8):
                r += ln
            elif op == 1:
                indels.append((r + 1, "I", ln))
            elif op == 2:
                indels.append((r + 1, "D", ln))
                r += ln
            elif op == 3:
                r += ln
        carries_686_del = any(a == 85626686 and k == "D" for a, k, _ in indels)
        row = {"name": aln.query_name, "start1": aln.reference_start + 1,
               "strand": "-" if aln.is_reverse else "+", "qlen": aln.query_length,
               "nm": nm, "carries_686_D3": carries_686_del,
               "site_allele": (seq[m[POS0]] if POS0 in m else None),
               "allele_68701": (seq[m[85626700]] if 85626700 in m else None),
               "alleles": {str(p + 1): (seq[m[p]] if p in m else None)
                           for p in range(LEFT - 1, RIGHT)}}
        if nm == 0 and POS0 in m and (aln.reference_end or 0) >= POS0:
            for p, qi in m.items():
                if LEFT - 1 <= p < RIGHT:
                    per_pos_ref_allele_votes[p + 1][seq[qi]] += 1
        rows.append(row)
    ref_consensus = {}
    for p in sorted(per_pos_ref_allele_votes):
        c = per_pos_ref_allele_votes[p]
        top, n = c.most_common(1)[0]
        ref_consensus[str(p)] = {"ref_allele_from_NM0_reads": top, "support": n,
                                 "runner_up": ({k2: v2 for k2, v2 in c.items() if k2 != top} or None)}
    # cross-tab: site allele x deletion carriage
    tab = Counter()
    for row in rows:
        if row["site_allele"] is None:
            continue
        tab[(row["site_allele"], row["carries_686_D3"], row["allele_68701"])] += 1
    crosstab = {f"site={s},D3@686={'Y' if d else 'N'},base@68701={b}": n for (s, d, b), n in tab.items()}
    return {"n_reads": len(rows),
            "reference_reconstruction_NM0": ref_consensus,
            "crosstab_site_x_D3_x_68701": crosstab,
            "rows": rows}


for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    try:
        r = probe(bam)
        r.pop("rows", None)
        out[name] = r
    finally:
        # per-read rows for tumor only
        pass

# rerun tumor keeping rows
bam = bam_access.open_tumor()
out["tumor_rows"] = probe(bam)["rows"]
try:
    bam.close()
except Exception:
    pass

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "probe4.json"), "w") as fh:
    json.dump(out, fh, indent=2)
print("OK")