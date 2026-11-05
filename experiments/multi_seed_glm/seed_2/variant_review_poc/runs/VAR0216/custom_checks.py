"""Custom derived features for VAR0216 chr7:48508362 G>A.
Control analysis: compare end-distance distribution of ALT reads vs REF reads at
the same site, per strand; check local sequence context; local mismatch landscape
on alt reads (which bases mismatch, besides the variant itself).
Read-only; output written to custom_features.json inside this workdir.
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
sys.path.append("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")

import pysam

from bam_access import open_normal, open_tumor

CHROM, POS, REF, ALT = "chr7", 48508362, "G", "A"
POS0 = POS - 1  # 0-based

out = {}


def scan(handle, name):
    rec = {"near_end5_ref": 0, "near_end5_alt": 0, "ref_enddists": [], "alt_enddists": [],
           "alt_fwd_enddists": [], "alt_rev_enddists": [], "alt_read_flags": [],
           "other_alts": {}, "alt_by_start_delta": {}}
    for read in handle.fetch(CHROM, POS0, POS0 + 1):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        seq = read.query_sequence
        qual = read.query_qualities
        # find query offset of POS0
        pos_in_read = None
        for qpos, rpos in read.get_aligned_pairs(matches_only=False):
            if qpos is not None and rpos == POS0:
                pos_in_read = qpos
                break
        if pos_in_read is None:
            continue  # deletion at site
        base = seq[pos_in_read]
        end_dist = min(pos_in_read, len(seq) - 1 - pos_in_read)
        is_del = base is None
        if is_del:
            continue
        if base == ALT:
            rec["alt_enddists"].append(end_dist)
            rec["alt_read_flags"].append(
                {"qname": read.query_name, "start": read.reference_start,
                 "strand": "-" if read.is_reverse else "+",
                 "bq": qual[pos_in_read], "mapq": read.mapping_quality,
                 "dup": read.is_duplicate, "qcfail": read.is_qcfail,
                 "mate_rev": read.is_proper_pair, "end_dist": end_dist,
                 "nm": read.get_tag("NM") if read.has_tag("NM") else None})
            if read.is_reverse:
                rec["alt_rev_enddists"].append(end_dist)
            else:
                rec["alt_fwd_enddists"].append(end_dist)
            if end_dist <= 5:
                rec["near_end5_alt"] += 1
        elif base == REF:
            rec["ref_enddists"].append(end_dist)
            if end_dist <= 5:
                rec["near_end5_ref"] += 1
        else:
            rec["other_alts"][base] = rec["other_alts"].get(base, 0) + 1
    rec["n_ref"] = len(rec["ref_enddists"])
    rec["n_alt"] = len(rec["alt_enddists"])
    rec["ref_frac_near5"] = round(rec["near_end5_ref"] / rec["n_ref"], 3) if rec["n_ref"] else None
    rec["alt_frac_near5"] = round(rec["near_end5_alt"] / rec["n_alt"], 3) if rec["n_alt"] else None
    import statistics
    if rec["n_ref"]:
        rec["ref_enddist_median"] = statistics.median(rec["ref_enddists"])
    if rec["n_alt"]:
        rec["alt_enddist_median"] = statistics.median(rec["alt_enddists"])
        # alt reads whose variant falls at read end (dist<=5): which strand?
        rec["alt_near5_fwd"] = sum(1 for d in rec["alt_fwd_enddists"] if d <= 5)
        rec["alt_near5_rev"] = sum(1 for d in rec["alt_rev_enddists"] if d <= 5)
    out[name] = rec


scan(open_tumor(), "tumor")
scan(open_normal(), "normal")

# Fisher exact on the 2x2 (near5 vs not) ref vs alt in tumor
from math import comb

def fisher_2x2(a, b, c, d):
    n = a + b + c + d
    r1, c1 = a + b, a + c
    obs = comb(r1, a) * comb(n - r1, c1 - a)
    total = sum(comb(r1, x) * comb(n - r1, c1 - x) for x in range(max(0, c1 - (n - r1)), min(r1, c1) + 1))
    pv = sum(comb(r1, x) * comb(n - r1, c1 - x) for x in range(max(0, c1 - (n - r1)), min(r1, c1) + 1)
             if comb(r1, x) * comb(n - r1, c1 - x) <= obs * 1.0000001)
    return pv / total

t = out["tumor"]
out["fisher_nearend_ref_vs_alt_tumor_p"] = round(
    fisher_2x2(t["near_end5_alt"], t["n_alt"] - t["near_end5_alt"],
               t["near_end5_ref"], t["n_ref"] - t["near_end5_ref"]), 5)

with open("custom_features.json", "w") as f:
    json.dump(out, f, indent=2)
print(json.dumps(out["tumor"], default=str))
print(json.dumps(out["normal"], default=str))
print("fisher_p =", out["fisher_nearend_ref_vs_alt_tumor_p"])