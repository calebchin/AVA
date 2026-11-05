#!/usr/bin/env python
"""Extra context features for VAR0042 chr8:134551401 G>A (my own derived features).

Uses bam_access (same helper the shared extractor uses) to compute:
  - NM tag distribution for REF reads vs ALT reads (tumor) and all reads (normal):
    is NM=2 on alt reads just the background for this locus, or alt-specific?
  - MD-tag mismatch offsets relative to the locus (are mismatches a shared,
    systematic pattern across reads -> misalignment/context, or scattered noise?)
  - indel events (I/D CIGAR ops) within +-15bp of the locus in the window of reads.
"""
import json, os, sys, statistics as st
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

POS1 = 134551401
POS0 = POS1 - 1
CHROM = "chr8"


def md_offsets(aln, pos0):
    """Offsets (locus_pos - mismatch_ref_pos, signed; positive = mismatch upstream
    of the locus) from the MD tag, plus indel offsets from CIGAR."""
    out = []
    try:
        md = aln.get_tag("MD")
    except KeyError:
        return None, None
    refpos = aln.reference_start
    num = ""
    i = 0
    while i < len(md):
        c = md[i]
        if c.isdigit():
            num += c; i += 1; continue
        refpos += int(num) if num else 0
        num = ""
        if c in "ACGTNacgtn":
            if refpos != pos0:
                out.append(POS1 - refpos)  # + = mismatch is before locus
            refpos += 1; i += 1
        else:  # deletion run like ^AT
            j = i
            while j < len(md) and md[j] not in "ACGTNacgtn":
                j += 1
            if refpos + 1 != POS0 and refpos != POS0:
                out.append(("D", POS1 - (refpos + 1)))
            refpos += (j - i)
            i = j
    return out, refpos


def profile(sample_name, bam):
    rows = []
    indel_events = Counter()
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None:
                continue
            base = aln.query_sequence[qpos].upper() if aln.query_sequence else None
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            offs, _ = md_offsets(aln, POS0)
            # indels near locus from CIGAR
            refp = aln.reference_start
            cig_indels = []
            if aln.cigartuples:
                qpos_cursor = 0
                for op, ln in aln.cigartuples:
                    if op in (0, 7, 8):
                        refp += ln; qpos_cursor += ln
                    elif op == 1:
                        if abs((refp) - POS0) <= 15:
                            cig_indels.append(("I", ln, POS1 - refp))
                        qpos_cursor += ln
                    elif op == 2:
                        if abs((refp) + ln // 2 - POS0) <= 15:
                            cig_indels.append(("D", ln, POS1 - refp - ln))
                        refp += ln
                    elif op in (4, 5):
                        if op == 4:
                            qpos_cursor += ln
                pass
            rows.append(dict(base=base, nm=nm, offs=offs, indels=cig_indels,
                             is_rev=aln.is_reverse, mapq=int(aln.mapping_quality)))
    prim = rows
    ref_r = [r for r in prim if r["base"] == "G"]
    alt_r = [r for r in prim if r["base"] == "A"]
    nm_by_group = {}
    for name, grp in (("ref", ref_r), ("alt", alt_r), ("all", prim)):
        vals = [r["nm"] for r in grp if r["nm"] is not None]
        nm_by_group[name] = dict(n=len(vals),
                                 mean=round(float(st.mean(vals)), 2) if vals else None,
                                 median=(st.median(vals) if vals else None),
                                 dist=dict(Counter(vals)))
    offs_counter = Counter()
    for r in prim:
        for o in (r["offs"] or []):
            if isinstance(o, int):
                offs_counter[o] += 1
    res = dict(sample=sample_name, n_primary=0, groups={})
    res["n_primary"] = len(prim)
    res["groups"] = nm_by_group
    res["mismatch_offset_counter_top"] = [(k, v) for k, v in offs_counter.most_common(12)]
    res["reads_with_no_extra_mismatch"] = sum(1 for r in prim if not (r["offs"] or []))
    res["indels_within_15bp"] = dict(Counter((t, l) for r in prim for t, l, _ in r["indels"]))
    res["alt_only_offsets"] = dict(Counter(o for r in alt_r for o in (r["offs"] or []) if isinstance(o, int)))
    res["ref_only_offsets_top"] = [(k, v) for k, v in Counter(
        o for r in ref_r for o in (r["offs"] or []) if isinstance(o, int)).most_common(12)]
    return res


out = {}
with bam_access.open_tumor() as tb:
    out["tumor"] = profile("tumor", tb)
with bam_access.open_normal() as nb:
    out["normal"] = profile("normal", nb)

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0042/context_features_VAR0042.json", "w") as f:
    json.dump(out, f, indent=2, default=str)
print(json.dumps(out, indent=2, default=str))