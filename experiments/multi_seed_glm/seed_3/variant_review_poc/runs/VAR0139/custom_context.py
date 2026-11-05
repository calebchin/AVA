#!/usr/bin/env python
"""Custom context view for VAR0139 chr1:151033065 T>C (added on top of extractor):
  - base counts among reads overlapping locus within a +/-30bp window
  - full detail + mismatch positions of the single tumor alt read
  - neighbor-base context (conservation around locus)
"""
import sys, os, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

WORKDIR = os.path.dirname(os.path.abspath(__file__))
POS = 151033065          # 1-based
POS0 = POS - 1           # 0-based
CHROM = "chr1"

report = {"variant_id": "VAR0139", "locus": f"{CHROM}:{POS}", "samples": {}}

for label, opener in (("tumor", open_tumor), ("normal", open_normal)):
    inf = opener()
    base_counts = {}
    alt_reads_detail = []
    for rec in inf.fetch(CHROM, POS0 - 30, POS0 + 30):
        if rec.is_unmapped or rec.is_secondary or rec.is_supplementary or rec.is_duplicate:
            continue
        pairs = dict((rp, qp) for qp, rp in rec.get_aligned_pairs() if qp is not None)
        if POS0 not in pairs:
            continue
        qpos = pairs[POS0]
        qseq = rec.query_sequence.upper() if rec.query_sequence else ""
        bq = rec.query_qualities
        base = qseq[qpos] if qpos is not None and qpos < len(qseq) else "del"
        qual = bq[qpos] if qpos is not None and bq and qpos < len(bq) else None
        base_counts[base] = base_counts.get(base, 0) + 1
        if base == "C":
            d = {
                "read_name": rec.query_name,
                "flag": rec.flag,
                "strand": "-" if rec.is_reverse else "+",
                "mapq": rec.mapping_quality,
                "baseq": qual,
                "nm": rec.get_tag("NM") if rec.has_tag("NM") else None,
                "cigar": rec.cigarstring,
                "start_1based": rec.reference_start + 1,
                "end_1based": rec.reference_end,
                "read_len": rec.query_length,
                "qpos_of_alt": qpos,
                "dist_left": qpos,
                "dist_right": rec.query_length - 1 - qpos,
                "ins_size": rec.template_length,
                "mate_pos": rec.next_reference_start + 1 if rec.next_reference_start >= 0 else None,
            }
            # mismatch list
            try:
                refseq = inf.fetch(CHROM, rec.reference_start, rec.reference_end).upper()
            except Exception:
                refseq = ""
            mm = []
            for qp, rp in rec.get_aligned_pairs(matches_only=True):
                idx = rp - rec.reference_start
                if 0 <= idx < len(refseq) and qp < len(qseq) and qseq[qp] != refseq[idx]:
                    mm.append({"offset_vs_locus": (rp + 1) - POS, "tumor_q": qseq[qp], "ref": refseq[idx]})
            d["mismatches"] = mm
            d["n_mismatches"] = len(mm)
            alt_reads_detail.append(d)
    report["samples"][label] = {
        "base_counts_among_locus_overlapping_reads": base_counts,
        "alt_reads_detail": alt_reads_detail,
    }
    inf.close()

# neighbor base context in tumor (ref identity +/-3)
inf = open_tumor()
try:
    refseq = inf.fetch(CHROM, POS0 - 3, POS0 + 4).upper()
except Exception:
    refseq = ""
report["tumor_ref_context_pm3"] = refseq
inf.close()

out = os.path.join(WORKDIR, "VAR0139_custom_context.json")
with open(out, "w") as fh:
    json.dump(report, fh, indent=2)
print(json.dumps(report, indent=2))