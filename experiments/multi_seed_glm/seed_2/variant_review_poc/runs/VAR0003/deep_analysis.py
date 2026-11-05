#!/usr/bin/env python
"""Custom read-level views for VAR0003 chr7:71152318 C>A.
Views added over the shared extractor (which is left untouched):
  1) mate-pair concordance: for every read covering the site (and especially for
     the 3 alt reads), is the mate also spanning the site, and which base does
     the mate show (independent molecule-level confirmation)?
  2) window mismatch profile (pos +/- 30): per-position non-ref mismatch counts
     per read, split by whether the read supports the alt at the focal site.
     Flags alt reads whose alt call sits inside an otherwise mismatch-laden read
     (misalignment/damage) versus clean reads.
  3) per-read full observation table (name, start, mate start, strand, CIGAR ops).
"""
import os, sys, json, collections
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr7", 71152318, "C", "A"
POS0 = POS1 - 1
WIN = 30  # window on each side

out = {"variant_id": "VAR0003", "chrom": CHROM, "pos": POS1, "ref": REF, "alt": ALT, "samples": {}}

def mismatches_per_read(bam):
    """pos-0-keyed dict: read query_name -> list of (refpos0, base, bq) that differ
    from the pileup consensus at that column (consensus = majority base)."""
    region = bam.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1)
    reads = {}
    span = {}
    for aln in region:
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        qn = aln.query_name
        if aln.reference_end is None:
            span.setdefault(qn, (aln.reference_start, None))
            continue
        span[qn] = (int(aln.reference_start), int(aln.reference_end))
        # record the base/bq this read shows at every reference position it covers
        per = reads.setdefault(qn, {"obs": {}, "aln": aln})
        if aln.query_sequence is None:
            continue
        for qp, rp in aln.get_aligned_pairs(matches_only=True):
            if POS0 - WIN <= rp <= POS0 + WIN:
                per["obs"][rp] = (aln.query_sequence[qp].upper(),
                                  int(aln.query_qualities[qp]) if aln.query_qualities else None)
    # consensus per column
    counts = collections.defaultdict(collections.Counter)
    for qn, per in reads.items():
        for rp, (b, q) in per["obs"].items():
            counts[rp][b] += 1
    consensus = {rp: c.most_common(1)[0][0] for rp, c in counts.items()}
    # mismatch table relative to consensus
    mm = {}
    for qn, per in reads.items():
        mml = [(rp, b, q[1] if isinstance(q, tuple) else None) for rp, (b, q) in per["obs"].items()
               if rp in consensus and b != consensus[rp]]
        mm[qn] = sorted(mml)
        per["consensus_mm"] = mm[qn]
    return reads, span, consensus

for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    reads, span, consensus = mismatches_per_read(bam)
    # focal-site pileup (all primary reads incl. any base)
    focal = []
    alt_reads = []
    alt_names = []
    for qn, per in reads.items():
        b = per["obs"].get(POS0)
        if b is None:
            continue
        aln = per["aln"]
        row = dict(name=qn, base=b[0], bq=b[1], rev=bool(aln.is_reverse),
                   mapq=int(aln.mapping_quality), start=int(aln.reference_start),
                   mate_start=(int(aln.next_reference_start) if aln.next_reference_start >= 0 else None),
                   name_mate=aln.query_name)
        focal.append(row)
        if b[0] == ALT:
            alt_reads.append(row)
            alt_names.append(qn)
    # mate coverage: does the mate of each alt read also cover the focal site?
    mate_view = []
    for r in alt_reads:
        mstart, mend = span.get(r["name_mate"], (None, None))
        covers = bool(mstart is not None and mend is not None and mstart <= POS0 < mend)
        mate_base = None
        if covers:
            mb = reads.get(r["name_mate"], {}).get("obs", {}).get(POS0)
            mate_base = mb[0] if mb else None
        mate_view.append(dict(read=r["name_mate"], base=r["base"], mate_start=r["mate_start"],
                              mate_aln_start=mstart, mate_aln_end=mend, mate_covers_site=covers,
                              mate_base=mate_base,
                              same_pos=r["mate_start"] is not None and r["mate_start"] == r["start"]))
    # window mismatch profile: counts of consensus mismatches per column, and per-read mismatch counts
    col_mm = {}
    for rp, c in consensus.items():
        col_mm[rp + 0] = None
    # count mismatches per column (reads disagreeing with consensus)
    col_counts = collections.defaultdict(lambda: dict(total=0, mm=0, mm_by_base={}))
    for qn, per in reads.items():
        obs = per["obs"]
        mset = {rp for rp, _, _ in per.get("consensus_mm", [])} if "consensus_mm" in per else None
        for rp, (b, q) in obs.items():
            cc = col_counts[rp]
            cc["total"] += 1
    colmm = collections.defaultdict(int)
    for qn, per in reads.items():
        for rp, b, q in per.get("consensus_mm", []):
            colmm[rp] += 1
    # per-read mismatch burden split alt-vs-ref
    alt_mm_counts = [len(reads[qn].get("consensus_mm", [])) for qn in alt_names]
    ref_mm_counts = [len(per.get("consensus_mm", [])) for qn, per in reads.items()
                     if qn not in alt_names and per["obs"].get(POS0) and per["obs"][POS0][0] == REF]
    out["samples"][tag] = dict(
        n_reads_in_window=len(reads),
        focal_alt_rows=alt_reads,
        mate_view=mate_view,
        column_mismatch_profile={str(rp + 1): dict(consensus=consensus[rp], n_mm=colmm.get(rp, 0), total=col_counts[rp]["total"])
                                 for rp in range(POS0 - WIN, POS0 + WIN + 1) if rp in consensus and (colmm.get(rp, 0) > 0 or rp == POS0)},
        alt_read_window_mismatch_counts=dict(zip(alt_names, alt_mm_counts)),
        ref_read_window_mismatch_counts_mean=round(sum(ref_mm_counts) / len(ref_mm_counts), 2) if ref_mm_counts else None,
        ref_read_window_mismatch_counts_max=max(ref_mm_counts) if ref_mm_counts else None,
    )
    bam.close()

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "custom_views.json"), "w") as fh:
    json.dump(out, fh, indent=2, default=str)
print(json.dumps({k: v for k, v in out["samples"]["tumor"].items() if k != "column_mismatch_profile"} if "tumor" in out.get("samples", {}) else {"note": "build failed"}, indent=2, default=str)[:4000])