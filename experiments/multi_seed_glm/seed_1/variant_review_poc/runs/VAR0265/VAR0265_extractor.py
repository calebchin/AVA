"""Custom one-off context check for VAR0265 (chr13:84723629 T>C).

Derived from the shared extractor (copied into this folder and extended) to answer:
  1. NM-tag distribution of REF reads at this locus in tumor and normal
     (background misalignment rate -> is NM=1 on alt reads just "the variant itself"?)
  2. MD-tag inspection of alt reads: is the alt base the ONLY mismatch, or do alt
     reads carry a shared second mismatch (local misalignment / haplotype artifact)?
  3. Mate-pair character of alt reads (mate start, template length) -> fragments.
"""
import sys, json
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr13", 84723629, "T", "C"
POS0 = POS1 - 1
WINDOW = 15  # bp around the locus for MD-tag mismatch inspection

results = {}
for label in ("tumor", "normal"):
    bam = bam_access.open_tumor() if label == "tumor" else bam_access.open_normal()
    ref_nms, alts, others = [], [], []
    for r in bam.fetch(CHROM, POS0, POS0 + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        qpos = r.get_reference_positions(full_length=True)
        if POS0 not in qpos:
            continue
        idx = qpos.index(POS0)
        base = r.query_sequence[idx]
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        rec = {
            "name": r.query_name, "strand": "-" if r.is_reverse else "+",
            "base_q": r.query_qualities[idx], "mapq": r.mapping_quality, "nm": nm,
            "start_0b": r.reference_start,
            "mate_start_0b": r.next_reference_start, "tlen": r.template_length,
            "md": r.get_tag("MD") if r.has_tag("MD") else None,
        }
        if base == ALT:
            alts.append(rec)
        elif base == REF:
            ref_nms.append(nm)
        else:
            others.append(rec)

    md_detail = []
    for a in alts:
        md = a["md"]
        # decode MD mismatches within WINDOW of POS0 (excluding the alt position itself)
        sec = []
        if md:
            refpos, num = POS0, ""
            i = 0
            while i < len(md):
                c = md[i]
                if c.isdigit():
                    num += c
                    i += 1
                    continue
                refpos += int(num or 0)
                num = ""
                if c in "ACGTN":
                    if abs(refpos - POS0) <= WINDOW:
                        sec.append((refpos + 1, c))
                    refpos += 1
                elif c == "^":
                    j = md.index(next(ch for ch in md[i+1:] if ch.isdigit()), i) if False else md.index("A", i) if "A" in md[i+1:i+40] and md[i+1:md.index("0", i) if "0" in md[i:] else len(md)].isalpha() else i
                    # crude deletion handling: skip the deletion bases
                    j = i + 1
                    while j < len(md) and md[j] in "ACGTN":
                        j += 1
                    refpos += (j - i - 1)
                    i = j
                    continue
                i += 1
        md_detail.append({"name": a["name"], "md": md, "other_mismatches_in_window": sec})

    ref_nm_none = sum(1 for x in ref_nms if x is None)
    results[label] = {
        "ref_nm_dist": dict(sorted(Counter(ref_nms).items(), key=lambda kv: str(kv[0]))),
        "n_other_base_reads": len(others),
        "alt_count": len(alts),
        "alt_mate_starts": sorted(set(a["mate_start_0b"] for a in alts)),
        "alt_tlen": [abs(a["tlen"]) for a in alts],
        "alt_md_detail": md_detail,
    }

print(json.dumps(results, indent=1, default=str))