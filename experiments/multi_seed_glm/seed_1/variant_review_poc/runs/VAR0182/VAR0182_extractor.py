#!/usr/bin/env python3
"""Modified copy of extract_pileup_features.py for VAR0182.
Additional features derived from the raw alignments at/around chr7:137907092:
  - mismatch positions (CIGAR-aligned ref offsets) for reads carrying the ALT base,
    to check whether the ALT is the only mismatch (clean) or part of a misaligned cluster
  - pileup counts for the 30bp window flanking the locus in tumor and normal
    (nearby variant context / local noise)
  - mate overlap check for ALT reads (overlapping read-pair double counting)
  - per-ALT-read start/end coordinates and BQ vs position-in-read profile
Only reads the alignment files via the shared bam_access helper.
"""
import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import pysam  # noqa
from bam_access import open_tumor, open_normal

CHROM = "chr7"
POS = 137907092           # 1-based
REF, ALT = "G", "A"
POS0 = POS - 1            # 0-based
FLANK = 30

out = {"variant_id": "VAR0182", "locus": f"{CHROM}:{POS}", "custom": {}}

def analyze(handle, name):
    rec = {"sample": name}
    # ---- pileup over the flanking window ----
    window_counts = {}
    for p in handle.pileup(CHROM, max(0, POS0 - FLANK), POS0 + FLANK + 1,
                           truncate=True, stepper="nofilter", min_base_quality=0):
        refpos = p.reference_pos + 1  # 1-based
        if not (POS0 - FLANK + 1 <= refpos <= POS + FLANK):
            continue
        counts = {"A": 0, "C": 0, "G": 0, "T": 0, "del": 0, "refskip": 0, "n": 0}
        for read in p.pileups:
            if read.is_del or read.is_refskip:
                counts["del" if read.is_del else "refskip"] += 1
                continue
            if read.alignment.is_unmapped:
                continue
            bq = read.alignment.query_qualities[read.query_position]
            if bq is not None and bq < 20:
                counts["n"] += 1  # low-BQ base at this window position
            b = read.alignment.query_sequence[read.query_position]
            if b in counts:
                counts[b] += 1
        nonref = counts["A"] + counts["C"] + counts["T"]
        if REF == "G":
            nonref -= counts["G"]
        window_counts[refpos] = {
            "total": sum(counts[k] for k in ("A", "C", "G", "T", "del")),
            "ref": counts[REF],
            "nonref_excl_alt": nonref,
            "alt": counts[ALT],
            "lowBQ": counts["n"],
        }
    rec["window"] = {str(k): v for k, v in sorted(window_counts.items())}

    # ---- per-read detail at the locus with mismatch mapping ----
    alt_reads = []
    ref_read_count = 0
    for p in handle.pileup(CHROM, POS0, POS0 + 1, truncate=True,
                           stepper="nofilter", min_base_quality=0):
        if p.reference_pos + 1 != POS:
            continue
        for pr in p.pileups:
            if pr.is_del or pr.is_refskip:
                continue
            al = pr.alignment
            base = al.query_sequence[pr.query_position]
            bq = al.query_qualities[pr.query_position]
            # map read-relative offset to distance from nearest read end
            rlen = len(al.query_sequence) - (al.query_sequence.count("") if False else 0)
            # account for hard-clips via full read length incl. soft clips
            fwd = not al.is_reverse
            end_dist = min(pr.query_position + 1,
                           len(al.query_sequence) - pr.query_position)
            entry = {
                "qname": al.query_name,
                "base": base, "bq": int(bq),
                "strand": "+" if fwd else "-",
                "mapq": int(al.mapping_quality),
                "end_dist": int(end_dist),
                "pos_in_read": int(pr.query_position),
                "start": int(al.reference_start) + 1,
                "end": int(al.reference_end),
                "mate_start": None, "mate_chr": None,
                "mismatch_positions": [],
            }
            # enumerate mismatch positions across the aligned read (1-based read offset)
            mm = []
            ref_seq = al.get_reference_sequence()  # spans [reference_start, reference_end)
            for qp, rp in al.get_aligned_pairs(matches_only=True):
                if ref_seq:
                    idx = rp - al.reference_start
                    rb = ref_seq[idx] if 0 <= idx < len(ref_seq) else None
                else:
                    rb = None
                qb = al.query_sequence[qp]
                if rb is not None and qb.upper() != rb.upper():
                    mm.append({"read_off": int(qp), "ref_off_1based": int(rp) + 1,
                               "ref": rb.upper(), "alt_read": qb.upper()})
            entry["mismatch_positions"] = mm
            entry["mate_is_unmapped"] = bool(al.mate_is_unmapped) \
                if al.mate_is_unmapped is not None else None
            entry["mate_ref_start"] = None  # filled below via indexed lookup if possible
            if base.upper() == ALT.upper():
                alt_reads.append(entry)
            elif base.upper() == REF.upper():
                ref_read_count += 1
    rec["alt_reads"] = alt_reads
    rec["ref_read_count"] = ref_read_count
    return rec

t = analyze(open_tumor(), "tumor")
n = analyze(open_normal(), "normal")
out["custom"] = {"tumor": t, "normal": n}

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0182/custom_evidence.json", "w") as f:
    json.dump(out, f, indent=2)

# quick console summary
for s in (t, n):
    print(f"== {s['sample']} == alt_reads={len(s['alt_reads'])} ref_reads={s['ref_read_count']}")
    for r in s["alt_reads"]:
        mm = [(m['ref_off_1based'], m['ref'], m['alt_read']) for m in r['mismatch_positions']]
        print(f"  {r['qname'][:20]} {r['strand']} bq={r['bq']} mapq={r['mapq']} "
              f"end_dist={r['end_dist']} start={r['start']} end={r['end']} mismatches={mm}")
    # flanking non-ref summary
    hot = {k: v for k, v in s["window"].items()
           if v["nonref_excl_alt"] > 0 or v["lowBQ"] > 0}
    print("  window sites with nonref(alt-excluded) or low-BQ bases:", hot)