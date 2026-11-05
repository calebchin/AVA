"""VAR0031 supplemental read-level views: flanking mismatch window + per-read detail.

Uses the SHARED read-only bam_access helper (scripts dir added to path; nothing
under scripts/ is modified). Changes vs the stock extractor: (1) adds a +/-15bp
neighborhood pileup in the tumor at chr2:73231720, reporting per-position counts of
non-reference bases among the 3 candidate-alt reads versus the 35 ref reads, to test
for a local misalignment/mismatch cluster around the alt reads; (2) dumps mate and
flag detail for tumor alt reads; (3) re-checks the normal alt read's surroundings.
"""
import os, sys, json
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr2", 73231720
POS0 = POS - 1
FLANK = 15

def window_reads(bam, sample):
    """Every primary read overlapping POS, with its aligned sequence over the window."""
    out = []
    for aln in bam.fetch(CHROM, POS0 - FLANK, POS0 + FLANK + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        refseq_at = {}
        seq = aln.query_sequence
        if seq is None:
            continue
        for q, r in aln.get_aligned_pairs(with_seq=False):
            if q is None or r is None:
                continue
            refseq_at[r] = seq[q]
        out.append(dict(
            name=aln.query_name, rev=aln.is_reverse, mapq=aln.mapping_quality,
            start=aln.reference_start, end=aln.reference_end,
            base=refseq_at.get(POS0), has_pos=POS0 in refseq_at,
            mism_window={r: b for r, b in refseq_at.items()
                         if b is not None and b.isupper() and abs(r - POS0) <= FLANK},
            is_prop=aln.is_proper_pair,
            ins=aln.infer_query_length() and aln.template_length,
        ))
    return out

report = {}
for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    reads = window_reads(bam, tag)
    bam.close()
    alt_reads = [r for r in reads if r["base"] == "G"]
    ref_reads = [r for r in reads if r["base"] == "C" and r["has_pos"]]
    ref_window_counts = {}
    alt_window_counts = {}
    # reference consensus per window position = majority base among ref reads
    for r in ref_reads:
        for p in r["mism_window"]:
            ref_window_counts[p] = ref_window_counts.get(p, 0) + 1
    # alt-reads' deviations from the ref-read consensus (proxy: count of reads showing
    # >=1 extra differing base in the window is not directly computable without refseq;
    # instead record raw window base strings for alt reads and their identity)
    detail_alt = []
    for r in sorted(alt_reads, key=lambda x: (x["start"],)):
        detail_alt.append(r)
    report[tag] = dict(
        n_window_reads=len(reads),
        alt_reads=detail_alt,
        ref_n=len(ref_reads),
    )

# Per-read window fingerprints of the 3 tumor alt reads vs a sample of ref reads:
# print positions outside POS where each alt read's base disagrees with the majority
# of ref reads at that same window position.
bt = bam_access.open_tumor()
treads = window_reads(bt, "tumor"); bt.close()
alt = [r for r in treads if r["base"] == "G" and r["has_pos"]]
ref = [r for r in treads if r["base"] == "C" and r["has_pos"]]
consensus = {}
for p in range(POS0 - FLANK, POS0 + FLANK + 1):
    c = {}
    for r in ref:
        b = r["mism_window"].get(p)
        if b:
            c[b] = c.get(b, 0) + 1
    if c:
        consensus[p] = max(c, key=c.get)
summary = []
for r in alt:
    dev = [f"{p-POS0:+d}:{r['mism_window'][p]}" for p in sorted(r["mism_window"])
           if p != POS0 and r["mism_window"].get(p) and r["mism_window"][p] != consensus.get(p)
           and p in [x for rr in ref for x in rr["mism_window"]]]
    cov_positions = sum(1 for p in range(POS0 - FLANK, POS0 + FLANK + 1) if p in r["mism_window"])
    summary.append(dict(name=r["name"], rev=r["rev"], mapq=r["mapq"], start=r["start"],
                        end=r["end"], window_cov=cov_positions,
                        extra_deviations=dev))
report["tumor_alt_read_window_profile"] = summary

# Same for the ref reads: baseline deviation rate in the window
ref_devs = []
for r in ref:
    dev = sum(1 for p in r["mism_window"]
              if p != POS0 and r["mism_window"][p] != consensus.get(p)
              and p in consensus)
    covered = sum(1 for p in range(POS0 - FLANK, POS0 + FLANK + 1) if p in r["mism_window"])
    ref_devs.append(dev / max(covered, 1))
report["tumor_ref_window_dev_rate"] = dict(
    n=len(ref_devs), mean=round(sum(ref_devs) / len(ref_devs), 4),
    max=round(max(ref_devs), 4))

out_path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0031/supplement.json"
with open(out_path, "w") as fh:
    json.dump(report, fh, indent=2, default=str)
print(json.dumps(dict(alt_window_profile=summary,
                      ref_dev_rate=report["tumor_ref_window_dev_rate"],
                      normal_alt_reads=report["normal"]["alt_reads"]), indent=1))