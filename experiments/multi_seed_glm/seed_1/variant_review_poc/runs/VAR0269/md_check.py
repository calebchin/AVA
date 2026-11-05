#!/usr/bin/env python
"""Follow-up: where are the non-locus mismatches on VAR0269 alt reads?
Parse MD tags (no reference fasta needed) to map extra mismatches to reference
positions relative to the locus, and check whether they cluster at one position
(shared misalignment/indel signature) or are scattered (random error).
"""
import sys, os, json, statistics as st
from collections import Counter

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access

CHROM, POS1, POS0 = "chr14", 96767888, 96767887

out = {"tumor": {"alt_extra_mm_offsets": [], "alt_mm_read_bases": [], "alt_mm_detail": [],
                 "ref_mm_offsets": [], "off_locus_pos_counts": Counter(),
                 "nm_hist_alt": {}, "nm_hist_ref": {}}}
for name, opener in (("tumor", bam_access.open_tumor),):
    bam = opener()
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None or not aln.has_tag("MD"):
                continue
            base = aln.query_sequence[qpos].upper()
            is_alt = (base == "G")
            md = aln.get_tag("MD")
            # parse MD: numbers = matches, letters (0-9 before) = mismatch read bases, ^X = deletion
            i, n = 0, len(md)
            refpos = aln.reference_start
            mm = []  # (refpos, readbase)
            while i < n:
                c = md[i]
                if c.isdigit():
                    j = i
                    while j < n and md[j].isdigit():
                        j += 1
                    refpos += int(md[i:j]); i = j
                elif c == "^":
                    j = i + 1
                    while j < n and md[j].isalpha():
                        j += 1
                    refpos += (j - i - 1); i = j
                elif c.isalpha():
                    mm.append((refpos, c.upper()))
                    refpos += 1; i += 1
                else:
                    i += 1
            other = [(rp, b) for rp, b in mm if rp != POS0]
            nm = aln.get_tag("NM")
            tgt = out[name]
            for h, d in ((tgt["nm_hist_alt"], is_alt), (tgt["nm_hist_ref"], not is_alt)):
                key = str(nm)
                h[key] = (h[key] if isinstance(h.get(key), int) else (h[key] or 0)) if False else h.get(key, 0) + (1 if d else 0)
            if is_alt:
                for rp, b in other:
                    tgt["alt_extra_mm_offsets"].append(rp - POS0)
                    tgt["alt_mm_read_bases"].append(b)
                    tgt["alt_mm_detail"].append(dict(
                        refpos=rp, read_base=b, offset=rp - POS0,
                        read_start=aln.reference_start, strand="-" if aln.is_reverse else "+",
                        mapq=aln.mapping_quality,
                        dist_to_alt=rp - POS0))
            else:
                tgt["ref_mm_offsets"].extend(rp - POS0 for rp, b in other)
        break
    bam.close()

t = out["tumor"]
t["off_locus_pos_counts"] = dict(sorted(Counter(t["alt_mm_detail"][k]["refpos"] for k in range(len(t["alt_mm_detail"]))).items())) if t["alt_mm_detail"] else {}
# summarize
t["sum"] = dict(
    n_alt=t["nm_hist_alt"], n_ref=t["nm_hist_ref"],
    n_extra_mm_on_alt=len(t["alt_extra_mm_offsets"]),
    offset_dist=dict(Counter(t["alt_extra_mm_offsets"])),
    most_common_positions=Counter(t["alt_extra_mm_offsets"]).most_common(10),
    read_base_counts=dict(Counter(t["alt_mm_read_bases"])),
)
print(json.dumps(t["sum"], indent=2))
print("detail sample:", json.dumps(t["alt_mm_detail"][:25], indent=1))
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "md_check.json"), "w") as f:
    json.dump(out, f, indent=1)