#!/usr/bin/env python
"""Follow-up: characterize the offset+2 co-mismatch at chr8:134551399 for VAR0042.
Piles up chr8:134551398..134551402 in tumor and normal; reports base counts,
BQ, strand, and MD-tag reference letters at the mismatch for alt reads."""
import json, sys, statistics as st
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

POS1 = 134551401
POS0 = POS1 - 1
CHROM = "chr8"
LO = POS1 - 3
HI = POS1 + 2  # 1-based window: 134551398..134551402


def md_letters(aln):
    """list of (refpos1, ref_letter) mismatches from MD."""
    try:
        md = aln.get_tag("MD")
    except KeyError:
        return []
    out, refpos, num, i = [], aln.reference_start, "", 0
    while i < len(md):
        c = md[i]
        if c.isdigit():
            num += c; i += 1; continue
        refpos += int(num) if num else 0; num = ""
        if c in "ACGTN":
            out.append((refpos + 1, c)); refpos += 1; i += 1
        else:
            j = i + 1
            while j < len(md) and md[j] not in "ACGTN":
                j += 1
            refpos += j - i; i = j
    return out


def pileup_window(bam, name):
    res = {}
    for col in bam.pileup(CHROM, LO - 1, HI, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p1 = col.reference_pos + 1
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None:
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            mds = md_letters(aln)
            md_here = [l for p, l in mds if p == p1]
            md_locus = [l for p, l in mds if p == POS1]
            res.setdefault(p1, []).append(dict(base=base, bq=bq, rev=aln.is_reverse,
                                               mapq=int(aln.mapping_quality),
                                               md_here=md_here[0] if md_here else None,
                                               md_locus=md_locus[0] if md_locus else None,
                                               nm=(aln.get_tag("NM") if aln.has_tag("NM") else None)))
    out = {}
    for p1, lst in sorted(res.items()):
        bc = Counter(r["base"] for r in lst)
        bq_by_base = {}
        for b in set(bc):
            vals = [r["bq"] for r in lst if r["base"] == b and r["bq"] is not None]
            bq_by_base[b] = dict(n=len(vals), med=(st.median(vals) if vals else None))
        rev_var = Counter(r["rev"] for r in lst if r["base"] not in ("G",) and b is not None)
        # detail: reads with locus-alt A — their base at this pos
        locus_alt_reads = [r for r in lst if r["base"] and r["md_locus"] == "A"]
        var_here = Counter(r["base"] for r in locus_alt_reads)
        out[p1] = dict(counts=dict(bc), bq_by_base={b: v for b, v in bq_by_base.items()},
                       reads_with_locusAlt=len(locus_alt_reads),
                       base_at_pos_among_locusAlt_reads=dict(var_here) if p1 != POS1 else None)
    return dict(sample=name, positions=out)


with bam_access.open_tumor() as tb:
    tu = pileup_window(tb, "tumor")
with bam_access.open_normal() as nb:
    no = pileup_window(nb, "normal")
out = dict(tumor=tu, normal=no)
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0042/offset2_features_VAR0042.json", "w") as f:
    json.dump(out, f, indent=2, default=str)
print(json.dumps(out, indent=2, default=str))