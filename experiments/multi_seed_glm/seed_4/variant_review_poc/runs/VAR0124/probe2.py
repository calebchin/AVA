#!/usr/bin/env python
"""Second-pass probes for VAR0124:
 A. span/length structure of every primary read covering 73953140-73953156
    (are alt reads' shared ref_end ~73953163/64 shared with ref reads too?)
 B. per-reference-position error rate among reverse-strand reads in
    73953130-73953180, split by whether the position is <=20bp from the
    reverse read's query 5' end (tail) or further in -- detect a tail-end
    systematic error (all reads end at nearly the same reference base).
 C. mismatch totals via MD/NM tags per read, and per-read aligned length.
"""
import sys, json, statistics as st
from collections import Counter, defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

BAM = bam_access.open_tumor()
CHROM, POS0 = "chr8", 73953148 - 1

reads = []
for col in BAM.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        reads.append(aln)

rep = {}
spans = Counter((int(a.reference_start), int(a.reference_end)) for a in reads)
rep["read_span_hist"] = {f"{s}-{e}": c for (s, e), c in sorted(spans.items())}
rep["read_len_align"] = dict(n=len(reads),
                             q_len_min=min(a.query_length for a in reads),
                             q_len_max=max(a.query_length for a in reads))

# MD-based mismatch extraction
def md_mm_positions(aln):
    try:
        md = aln.get_tag("MD")
    except KeyError:
        return None
    out = []
    rpos = aln.reference_start
    num = ""
    i = 0
    while i < len(md):
        c = md[i]
        if c.isdigit():
            num += c; i += 1; continue
        if c in "ACGTacgtN":
            out.append(dict(rpos=rpos + int(num or 0), base=c.upper(),
                            dist_from_q5=None, dist_from_q3=None))
            rpos += int(num or 0) + 1
            num = ""
        elif c == "^":
            j = i + 1
            while j < len(md) and not md[j].isdigit():
                j += 1
            rpos += (j - i - 1)
            i = j
            continue
        i += 1
    return out

per_read_mm = []
rev_tail_mm = Counter()      # mismatches on reverse reads at positions within 20bp of query 5' end
rev_int_mm = Counter()       # mismatches further in
rev_pos_mm = Counter()       # mismatches by reference position (tail-local reads)
rev_pos_cov = Counter()
fwd_mm = 0
tail_reads_mm = []
for a in reads:
    qpos_map = {rpos: qp for rpos, qp in a.get_aligned_pairs(matches_only=True)}
    qlen = a.query_length or len(a.query_sequence)
    mms = md_mm_positions(a) or []
    d = dict(qname=a.query_name, rev=a.is_reverse, nm=int(a.get_tag("NM")) if a.has_tag("NM") else -1,
             ref_start=int(a.reference_start), ref_end=int(a.reference_end), qlen=qlen,
             n_mm=len(mms), mm_positions=[m["rpos"] for m in mms])
    per_read_mm.append(d)
    for m in mms:
        rpos, qp = qpos_map.get(m["rpos"], (m["rpos"], None)), qpos_map.get(m["rpos"])
        if qp is None:
            continue
        if a.is_reverse:
            # query 5' end of a reverse read is qpos=0? No: query 5' end is qpos 0 in query coords,
            # which for a reverse read corresponds to reference_end-1. distance from q5 = qp.
            if qp <= 20:
                rev_tail_mm[m["rpos"] - POS0] += 1
            else:
                rev_int_mm[m["rpos"] - POS0] += 1
        else:
            fwd_mm += 1
    # coverage by reverse reads and whether variant-position offset matters
    for rpos, qp in ((r, q) for r, q in a.get_aligned_pairs(matches_only=True)):
        if a.is_reverse and abs(rpos - POS0) <= 25:
            rev_pos_cov[rpos - POS0] += 1

rep["per_read_mm"] = per_read_mm
rep["rev_mm_by_refpos_tail_le20"] = {str(k): v for k, v in sorted(rev_tail_mm.items())}
rep["rev_mm_by_refpos_internal"] = {str(k): v for k, v in sorted(rev_int_mm.items())}
rep["fwd_total_mm"] = fwd_mm
rep["rev_cov_by_refpos"] = {str(k): v for k, v in sorted(rev_pos_cov.items())}

# reverse reads whose alignment ends at ref_end 73953163/64: count
ends = Counter(int(a.reference_end) for a in reads if a.is_reverse)
starts = Counter(int(a.reference_start) for a in reads)
rep["rev_read_end_hist"] = {str(k): v for k, v in sorted(ends.items())}
rep["read_start_hist"] = {str(k): v for k, v in sorted(starts.items())}
print(json.dumps(rep, indent=1))