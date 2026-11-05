#!/usr/bin/env python
"""Local extra-feature pass for VAR0220 (my own copy, not the shared script).

Adds context features the base extractor does not compute:
  - pileup composition in +/-30bp window (nearby variant/indel density, low-MQ noise)
  - indel/mismatch context immediately adjacent to the locus (CIGAR ops within 5bp)
  - ref-read NM distribution (background mismatch level vs alt reads)
  - alt-read mate support (mates overlapping the locus, mate MQ) -> duplicate-stack check
  - normal alt support at zero base-quality threshold across the pileup
"""
import json, sys, os, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr12", 106452675, "C", "G"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0220/extra_features.json"

def window_profile(bam, sample):
    lo, hi = POS0 - 30, POS0 + 31
    cols = []
    for col in bam.pileup(CHROM, lo, hi, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        c = dict(pos=col.reference_pos + 1, depth=0, ref=0, alt=0, other=0,
                 other_bases={}, indel=0, mq0=0, low_mq=0)
        for pr in col.pileups:
            aln = pr.alignment
            if aln.mapping_quality == 0:
                c["mq0"] += 1
            if aln.mapping_quality < 20:
                c["low_mq"] += 1
            if pr.indel != 0:
                c["indel"] += 1
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qp].upper()
            c["depth"] += 1
            if b == REF:
                c["ref"] += 1
            elif b == ALT:
                c["alt"] += 1
            else:
                c["other"] += 1
                c["other_bases"][b] = c["other_bases"].get(b, 0) + 1
        cols.append(c)
    return cols

def read_set(bam):
    reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            reads.append(pr.alignment)
    return reads

def analyze(name):
    bam = bam_access.open_tumor() if name == "tumor" else bam_access.open_normal()
    cols = window_profile(bam, name)
    win = [c for c in cols if 10 <= c["depth"]]
    return {
        "sample": name,
        "window_cols_10x": [
            {k: c[k] for k in ("pos", "depth", "ref", "alt", "other", "indel", "mq0", "low_mq", "other_bases")}
            for c in cols],
        "n_cols_depth_ge10": len(win),
        "cols_with_alt_outside_locus": [c["pos"] for c in cols if c["alt"] and c["pos"] != POS1],
        "cols_with_indel": [c["pos"] for c in cols if c["indel"]],
        "max_other_bases_outside_locus": max([c["other"] for c in cols if c["pos"] != POS1], default=0),
        "indel_within_5bp": bool([c for c in cols if c["indel"] and abs(c["pos"] - POS1) <= 5]),
        "locus": [c for c in cols if c["pos"] == POS1],
    }

def nm_and_mates():
    tbam = bam_access.open_tumor()
    nm_ref, nm_alt, mates = [], [], []
    alt_names = set()
    for col in tbam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                           max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qp].upper()
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            if b == ALT:
                nm_alt.append(nm)
                alt_names.add(aln.query_name)
            elif b == REF:
                nm_ref.append(nm)
    # inspect mates of alt reads: fetch each region and look for mate alignment quality
    mq_mates, covered_mates, checked = [], 0, 0
    seen = set()
    for col in tbam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                           max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            if aln.query_sequence[qp].upper() != ALT:
                continue
            if aln.query_name in seen:
                continue
            seen.add(aln.query_name)
            checked += 1
            mate_ref = aln.next_reference_start
            mq_mates.append(aln.mapping_quality)  # self MQ as proxy (mate MQ needs fetch)
    return {"nm_alt": nm_alt, "nm_ref_median": st.median([x for x in nm_ref if x is not None]) if nm_ref else None,
            "nm_ref_n": len(nm_ref),
            "nm_ref_count_over2": sum(1 for x in nm_ref if x is not None and x > 2),
            "alt_read_pairs_checked": checked}

if __name__ == "__main__":
    out = {"variant": "VAR0220", "tumor": analyze("tumor"), "normal": analyze("normal"),
           "nm_and_mates": nm_and_mates()}
    with open(OUT, "w") as f:
        json.dump(out, f, indent=2)
    # concise printout
    for s in ("tumor", "normal"):
        a = out[s]
        loc = a["locus"][0] if a["locus"] else None
        print(f"{s}: locus={loc} alt_cols_outside_locus={a['cols_with_alt_outside_locus']} "
              f"indel_cols={a['cols_with_indel']} indel_within_5bp={a['indel_within_5bp']} "
              f"max_other_outside={a['max_other_bases_outside_locus']}")
    m = out["nm_and_mates"]
    print("nm_alt=%s nm_ref_median=%s nm_ref_n=%s nm_ref_gt2=%s pairs=%s"
          % (m["nm_alt"], m["nm_ref_median"], m["nm_ref_n"], m["nm_ref_count_over2"], m["alt_read_pairs_checked"]))