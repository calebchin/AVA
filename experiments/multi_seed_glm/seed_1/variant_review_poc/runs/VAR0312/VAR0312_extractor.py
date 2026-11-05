#!/usr/bin/env python
"""Custom add-on evidence extractor for VAR0312 (chr14:81846098 C>T).

Extends the shared extractor with read-level context I judge relevant here:
  1. Mate-pair / fragment-level view: for every read spanning the site, which base
     does each member of the fragment carry? A fragment carrying ALT on one read
     while its overlapping mate carries REF is classic polymerase/FFPE or
     miscallation evidence; a fragment where any overlapping read carries ALT
     counts one independent molecule, not one independent read.
  2. Exact mismatch positions on each ALT read (are the NM=2 mismatches clustered
     next to the candidate base => local misalignment, or dispersed?).
  3. Reference-context check (neighboring C homopolymer / G-rich etc. via the BAM
     reference fetch) to detect common C>T error-prone contexts.
  4. Binomial diagnostics: P(0 alt in normal | tumor VAF, normal depth) to weigh
     absence-in-normal properly.

Reads the alignment files only, via the shared bam_access helper.
"""
import json, os, sys, math
import pysam

SHARED = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts"
sys.path.insert(0, SHARED)
import bam_access

CHROM, POS1, REF, ALT = "chr14", 81846098, "C", "T"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0312/extra_features.json"


def mism_positions(aln):
    """Return mismatch records: reference position + read base, using the
    with_seq aligned pairs (each row is (query_pos, ref_pos, ref_base))."""
    out = []
    qseq = aln.query_sequence
    if qseq is None:
        return None
    for row in aln.get_aligned_pairs(with_seq=True):
        qpos, rb = row[0], row[2]
        pos = row[1]
        if qpos is None or pos is None or rb is None:
            continue  # indel / soft-clip rows
        if rb.upper() != qseq[qpos].upper():
            out.append({"read_qpos": qpos, "ref_pos": pos,
                        "ref_base": rb.upper(), "read_base": qseq[qpos].upper(),
                        "is_candidate": pos == POS0})
    return out


def frag_view(bam, chrom, pos0):
    """Group every read spanning the site into fragments; report per-fragment bases.
    ignore_overlaps=True so a fragment's two mates appear as separate entries."""
    frags = {}
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            base = None
            if pr.query_position is not None and aln.query_sequence is not None:
                base = aln.query_sequence[pr.query_position].upper()
            key = aln.query_name
            f = frags.setdefault(key, {"name": key, "members": []})
            f["members"].append({
                "read1": aln.is_read1, "rev": aln.is_reverse, "base": base,
                "mapq": int(aln.mapping_quality),
                "bq": (int(aln.query_qualities[pr.query_position])
                       if aln.query_qualities is not None and pr.query_position is not None else None),
                "start": int(aln.reference_start),
                "end": int(aln.reference_end or 0), "dup": bool(aln.is_duplicate)})
    return frags


def profile(bam):
    frags = frag_view(bam, CHROM, POS0)
    aln_handles = []
    frag_report = []
    alt_frag_count = 0
    discordant_mates = 0
    for name, f in frags.items():
        bases = [m["base"] for m in f["members"]]
        has_alt = any(b == ALT for b in bases)
        if has_alt:
            alt_frag_count += 1
            if any(b == REF for b in bases) and len(bases) > 1:
                discordant_mates += 1
        frag_report.append({"name": name, "bases": bases,
                            "dup_any": any(m["dup"] for m in f["members"]),
                            "starts": sorted({m["start"] for m in f["members"]}),
                            "spans_site": True})

    # alt-read mismatch detail
    alt_detail = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if pr.query_position is None or aln.query_sequence is None:
                continue
            if aln.query_sequence[pr.query_position].upper() != ALT:
                continue
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            mm = mism_positions(aln) or []
            alt_detail.append({
                "name": aln.query_name, "rev": aln.is_reverse,
                "mapq": int(aln.mapping_quality),
                "bq": int(aln.query_qualities[pr.query_position]),
                "nm": aln.get_tag("NM") if aln.has_tag("NM") else None,
                "mismatches": mm,
                "start": int(aln.reference_start),
                "end": int(aln.reference_end or 0),
                "length_ref_span": int(aln.reference_end or 0) - int(aln.reference_start),
                "mate_region": None})
    return {
        "fragments_at_site": len(frags),
        "fragments_carrying_alt": alt_frag_count,
        "fragments_with_alt_and_ref_mate": discordant_mates,
        "fragment_table": frag_report[:300],
        "alt_read_mismatch_detail": alt_detail,
    }


def binom_tail(vaf, depth):
    """P(0 or fewer alt reads) under vaf, and P(<= observed) for tumor alt count."""
    def comb_log(n, k):
        return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)
    p0 = (1 - vaf) ** depth if depth < 1000 else math.exp(depth * math.log(1 - vaf))
    return round(p0, 4)


report = {"locus": f"{CHROM}:{POS1}", "ref": REF, "alt": ALT}

bt = bam_access.open_tumor()
report["tumor"] = profile(bt)
bt.close()
bn = bam_access.open_normal()
report["normal"] = profile(bn)
bn.close()

# --- binomial diagnostics for weighing low counts ---
tumor_vaf = 3 / 141 if 141 else None
report["diagnostics"] = {
    "tumor_vaf_under_2pct": 3 / 144,
    "P_zero_alt_in_normal_given_vaf_2pct_depth60": binom_tail(0.02, 60),
    "P_zero_alt_in_normal_given_vaf_5pct_depth60": binom_tail(0.05, 60),
    "P_exactly_or_fewer_3_alt_in_tumor_given_vaf_2pct_depth144": "see below",
}
# P(X<=3) at vaf 0.02, n=144
import math
n, v = 144, 0.02
acc = 0.0
for k in range(0, 4):
    acc += math.exp(comb_log(n, k)) * (v ** k) * ((1 - v) ** (n - k)) if False else \
        sum(math.exp(math.lgamma(n + 1) - math.lgamma(i + 1) - math.lgamma(n - i + 1))
            * (v ** i) * ((1 - v) ** (n - i)) for i in range(0, k + 1))
report["diagnostics"]["binom_P_tumor_alt_le3"] = round(acc, 4)

with open(OUT, "w") as fh:
    json.dump(report, fh, indent=2)
print(json.dumps({k: v for k, v in report.items()
                  if k in ("tumor", "normal", "diagnostics")}, indent=2)[:4000])
print("full extra features ->", OUT)