#!/usr/bin/env python
"""Custom per-read context checks for VAR0085 (chr10:39329718 A>T).
Derived features beyond the base extractor:
  - per-read full mismatch positions (vs reference) for alt and ref reads
  - ref-read NM distribution comparison
  - read-group / mate context of alt reads
  - flanking pileup context (bases at pos-2..pos+2) for alt vs ref reads
Read-only: uses bam_access.open_tumor / open_normal.
"""
import os, sys, json, statistics as st
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr10", 39329718, "A", "T"
POS0 = POS1 - 1
FLANK = 30  # context window

# fetch reference sequence for the window from the bam handle's ref
def fetch_ref(bam, chrom, p0, p1):
    return bam.fetch(chrom, p0, p1)


def analyze(bam, label):
    win_lo, win_hi = POS0 - FLANK, POS0 + FLANK + 1

    rows = []
    for col in bam.pileup(CHROM, win_lo, win_hi, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if pr.query_position is None:
                continue
            rows.append((aln, col.reference_pos, pr.query_position))

    per_read = {}
    for aln, rpos, qpos in rows:
        key = (aln.query_name, aln.reference_start, aln.is_reverse, aln.mapping_quality)
        d = per_read.setdefault(key, {"mism_pos": [], "bases": {}, "is_rev": aln.is_reverse,
                                      "mapq": aln.mapping_quality, "rg": None,
                                      "start": aln.reference_start,
                                      "mate_start": (aln.next_reference_start if aln.next_reference_start >= 0 else None),
                                      "len": aln.query_length or len(aln.query_sequence or "")})
        b = aln.query_sequence[qpos].upper()
        d["bases"][rpos] = b
        d["rg"] = aln.get_tag("RG") if aln.has_tag("RG") else None

    # classify reads by the candidate base
    alt_reads, ref_reads = [], []
    mism_counter_alt = Counter(); mism_counter_all = Counter()
    for key, d in per_read.items():
        base = d["bases"].get(POS0)
        if base is None:
            continue
        # count mismatches vs a local consensus: approximate using majority at each col
        d["candidate_base"] = base
        (alt_reads if base == ALT else ref_reads).append(d)

    # local consensus per column from ref_reads (approx reference)
    cols = {}
    for d in ref_reads:
        for rpos, b in d["bases"].items():
            cols.setdefault(rpos, []).append(b)
    consensus = {rpos: Counter(v).most_common(1)[0][0] for rpos, v in cols.items()}

    for group, name in ((alt_reads, "alt"), (ref_reads, "ref")):
        nms, mpos, bqs_at_site = [], [], []
        for d in group:
            mm = [rpos for rpos, b in d["bases"].items() if consensus.get(rpos) and b != consensus.get(rpos)]
            nms.append(len(mm))
            for r in mm:
                mpos.append(r - POS0)
            bqs_at_site.append(None)
        rel = Counter(mpos)
        out = dict(label=name, n=len(group),
                   nm_median=(round(float(st.median(nms)), 2) if nms else None),
                   nm_mean=(round(float(st.mean(nms)), 2) if nms else None),
                   nm_min=(min(nms) if nms else None),
                   nm_hist=dict(Counter(nms)),
                   mismatch_positions_rel_to_site=sorted(rel.items())[:200])
        print(label, name, json.dumps(out)[:2000])
    # read groups among alt reads
    print(label, "alt_RG_counts", dict(Counter(d["rg"] for d in alt_reads)))
    print(label, "alt_starts", sorted(d["start"] for d in alt_reads))
    print(label, "alt_mate_starts", sorted(d["mate_start"] for d in alt_reads))
    print(label, "alt_lens", dict(Counter(d["len"] for d in alt_reads)))
    # candidate base neighborhood mean in alt reads: bases at POS0-1, POS0+1
    print(label, "alt_neighbors", dict(Counter((d["bases"].get(POS0-1), d["bases"].get(POS0)) for d in alt_reads)))
    print(label, "ref_neighbors", dict(Counter((d["bases"].get(POS0-1), d["bases"].get(POS0)) for d in ref_reads)))
    print("----")


bt = bam_access.open_tumor()
analyze(bt, "TUMOR"); bt.close()
bn = bam_access.open_normal()
analyze(bn, "NORMAL"); bn.close()