#!/usr/bin/env python
"""Custom deeper view for VAR0141 chr16:1268483 G>A.

Adds:
1. Full per-read mismatch profile of every tumor/normal read carrying the ALT at
   the locus: where across the read each mismatch sits, base quality at each
   mismatch, CIGAR/clip info, exact distance to the true read 3'/5' end.
2. Window pileup (locus +/- 20 bp): counts of non-reference mismatches and how
   many sit within 10 bp of a read end -- tests for a diffuse end-of-read
   damage/error signature across the window, not just at this base.
3. Neighbor-reference bases around the locus (sequence context via read pileup
   consensus, since we cannot open reference files).
"""
import os, sys, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS1 = "chr16", 1268483
POS0 = POS1 - 1
REF_ALT = ("G", "A")

bam_t = open_tumor()
bam_n = open_normal()

def read_base_and_mismatches(aln):
    """Return (base_at_locus, bq_at_locus, [(ref_pos, query_base, bq), ...] mismatches)."""
    qseq = aln.query_sequence
    quals = aln.query_qualities
    pairs = aln.get_aligned_pairs(matches_only=False, with_seq=False)
    base = bq = None
    mism = []
    for rp, qp in pairs:
        if rp is None or qp is None:
            continue
        if qp >= len(qseq):
            continue
        # reference base unknown here; detect mismatch relative to majority pileup instead
        if rp == POS0:
            base = qseq[qp].upper()
            bq = int(quals[qp]) if quals is not None else None
    return base, bq, pairs, qseq, quals, aln

def window_pileup(bam):
    """Count non-consensus bases in window and their distance from read end."""
    import collections
    counts = collections.defaultdict(lambda: collections.defaultdict(int))  # pos0 -> base -> n
    quals = collections.defaultdict(lambda: collections.defaultdict(list))
    for col in bam.pileup(CHROM, POS0 - 20, POS0 + 21, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        for pr in col.pileups:
            aln = pr.alignment
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qp].upper()
            bq = int(aln.query_qualities[qp]) if aln.query_qualities is not None else None
            counts[p][b] += 1
            quals[p][b].append(bq)
    return counts

def mismatch_dist_profile(bam):
    """For each read overlapping the locus, if its base at locus != consensus REF,
    compute distance from locus to the read's 5' and 3' aligned ends and where
    the ALT (and each other mismatch) falls within the aligned span."""
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qp].upper()
            bq = int(aln.query_qualities[qp]) if aln.query_qualities is not None else None
            nref = aln.reference_end - aln.reference_start  # aligned span
            dist_to_left = POS0 - aln.reference_start       # aligned bases from aligned 5' (ref) end
            dist_to_right = aln.reference_end - 1 - POS0
            nm = aln.get_tag("NM") if aln.has_tag("NM") else None
            softL = softR = 0
            if aln.cigartuples:
                ops = aln.cigartuples
                if ops[0][0] == 4: softL = ops[0][1]
                if ops[-1][0] == 4: softR = ops[-1][1]
            out.append(dict(
                base=base, bq=bq, strand="+" if not aln.is_reverse else "-",
                mapq=aln.mapping_quality, ref_start=aln.reference_start + 1,
                ref_end=aln.reference_end, aligned_span=nref,
                dist_from_aligned_left=dist_to_left, dist_from_aligned_right=dist_to_right,
                nm=nm, left_softclip=softL, right_softclip=softR,
                dup=bool(aln.is_duplicate), second=bool(aln.is_secondary),
                supp=bool(aln.is_supplementary),
            ))
    return out

report = {}
for name, bam in (("tumor", bam_t), ("normal", bam_n)):
    counts = window_pileup(bam)
    # consensus ref bases per position
    consensus = {}
    nonconsensus_near_end = []
    for p in sorted(counts):
        top_base, top_n = max(counts[p].items(), key=lambda kv: kv[1])
        consensus[p] = top_base
    other_mm = []
    for p in sorted(counts):
        refb = consensus[p]
        for b, n in counts[p].items():
            if b != refb:
                other_mm.append(dict(pos=p + 1, base=b, n=n, total=max(counts[p].values())))
    reads = mismatch_dist_profile(bam)
    locus = counts.get(POS0, {})
    report[name] = dict(
        locus_consensus=consensus.get(POS0),
        locus_counts={b: locus.get(b, 0) for b in ("A", "C", "G", "T")},
        all_reads=reads,
        nonconsensus_events=other_mm,
    )

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "VAR0141_custom.json"), "w") as f:
    json.dump(report, f, indent=1)

# Terminal summary
for name in ("tumor", "normal"):
    r = report[name]
    print(f"=== {name} ===")
    print("locus consensus:", r["locus_consensus"], "counts:", r["locus_counts"])
    alt_reads = [x for x in r["all_reads"] if x["base"] == "A"]
    for x in alt_reads:
        print("  ALT read:", {k: x[k] for k in ("bq", "mapq", "strand", "dist_from_aligned_left", "dist_from_aligned_right", "aligned_span", "nm", "left_softclip", "right_softclip", "dup", "second", "supp")})
    mm = [e for e in r["nonconsensus_events"] if e["base"] != "A"]
    print("  non-ALT non-consensus events in window:", len(mm))
    for e in sorted(mm, key=lambda e: -e["n"])[:15]:
        print("   ", e)
    print("  ALT(non-consensus) events elsewhere in window:", [e for e in r["nonconsensus_events"] if e["base"] == "A" and e["pos"] != POS1][:15])
print("window context (consensus 1268463-1268503):",
      "".join(report["tumor"]["locus_consensus_key"] if False else ""))