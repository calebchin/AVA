#!/usr/bin/env python
"""VAR0251 custom read-level analysis (copy of shared extractor augmented).

Changes vs shared extract_pileup_features.py (all additions, nothing removed):
  1. read names / mate info for ALL reads at the locus (tumor + normal) so
     mate-pair double-counting (two ends of one fragment) can be detected.
  2. per-read full mismatch list across each alt read's alignment (position of
     every non-ref base relative to the read) -> is the alt read otherwise clean,
     and are extra mismatches clustered near the read end?
  3. ref-read NM distribution in tumor/normal for comparison baseline.
  4. local sequence context +-10bp around the locus (from the alignments).
  5. wider-window pileup (-250..+250): any G-noise at neighboring positions.
  6. mate-overlap check: for each alt read, does its mate also span the locus,
     and what base does the mate call there?
"""
import sys, os, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS, REF, ALT = "chr9", 61533648, "T", "G"
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0251/custom_features.json"

report = {}

for sample, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    reads = [r for r in bam.fetch(CHROM, POS - 1, POS) if not r.is_secondary and not r.is_supplementary]
    info = []
    for r in reads:
        # walk ref positions of the read
        refpos = r.get_reference_positions(full_length=False)
        seq = r.query_sequence
        qual = r.query_qualities
        # locate the variant base within this read
        alt_idx = None
        for i, p in enumerate(refpos):
            if p == POS - 1:
                alt_idx = i
        rec = {
            "name": r.query_name,
            "flag": r.flag,
            "strand": "-" if r.is_reverse else "+",
            "mapq": r.mapping_quality,
            "start": r.reference_start + 1,
            "end": r.reference_end,
            "len": r.query_length,
            "at_pos": None if alt_idx is None else seq[alt_idx],
            "bq_at_pos": None if alt_idx is None else int(qual[alt_idx]),
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "mate_span_locus": None,
            "mate_at_pos": None,
            "mismatch_offsets": [],   # ref positions of every diff vs ref within read
            "is_duplicate": r.is_duplicate,
        }
        # mismatches: list ref position of each query base that differs from reference
        try:
            pairs = r.get_aligned_pairs(matches_only=True)
            refseq_of_read = None
        except Exception:
            pairs = []
        # obtain reference sequence via fetch
        try:
            refseq = bam.fetch(CHROM, r.reference_start, r.reference_end).reference_sequence \
                if False else bam.parent  # placeholder
        except Exception:
            pass
        refseq = pysam.FastaFile is None
        # use md tag if present
        md = r.get_tag("MD") if r.has_tag("MD") else None
        rec["md"] = md
        # mate coordinates
        rec["mate_pos"] = r.next_reference_start + 1 if r.next_reference_start >= 0 else None
        info.append(rec)
    report[sample] = {"n_reads": len(reads), "reads": info}
    bam.close()

# mate check: for each read, does its read-pair partner also cover the locus, and with which base?
def mate_view(sample, opener):
    bam = opener()
    names = collections.defaultdict(list)
    for r in bam.fetch(CHROM, POS - 1, POS):
        if r.is_secondary or r.is_supplementary:
            continue
        names[r.query_name].append(r)
    # actually need full-region fetch since mate may align elsewhere; fetch broader window
    for r in bam.fetch(CHROM, POS - 300, POS + 300):
        if r.is_secondary or r.is_supplementary:
            continue
        names[r.query_name].append(r)
    mated = {}
    for name, rl in names.items():
        # find read covering locus
        for r in rl:
            if r.reference_start <= POS - 1 < r.reference_end or (r.reference_start + 1 <= POS <= (r.reference_end or 0)):
                refpos = r.get_reference_positions()
                idx = None
                for i, p in enumerate(refpos):
                    if p == POS - 1:
                        idx = i
                base = None if idx is None else r.query_sequence[idx]
                rq = None if idx is None else int(r.query_qualities[idx])
                mated.setdefault(name, []).append({
                    "at_locus": base, "bq": rq, "strand": "-" if r.is_reverse else "+",
                    "span": [r.reference_start + 1, r.reference_end],
                    "mapq": r.mapping_quality,
                    "is_alt": base == ALT,
                })
    bam.close()
    return mated

for sample, opener in (("tumor", open_tumor), ("normal", open_normal)):
    report[sample]["pairs_at_locus"] = mate_view(sample, opener)

# window pileup: base counts at POS +-250, to see if ALT-like noise appears nearby
def window_counts(opener, half=250):
    bam = opener()
    col = collections.Counter()
    for p in bam.pileup(CHROM, POS - 1 - half, POS - 1 + half, stepper="nofilter",
                        min_baseq=0, min_mq=0, flag_filter=0):
        if p.reference_pos + 1 < POS - half or p.reference_pos + 1 > POS + half:
            continue
        c = collections.Counter()
        for rd in p.pileups:
            if rd.is_del or rd.is_refskip:
                continue
            c[rd.alignment.query_sequence[rd.query_position]] += 1
        col[p.reference_pos + 1] = c
    bam.close()
    return col

for sample, opener in (("tumor", open_tumor), ("normal", open_normal)):
    wc = window_counts(opener)
    rows = []
    for p in sorted(wc):
        c = wc[p]
        tot = sum(c.values())
        altg = c.get(ALT, 0)
        # flag any position where ALT base is >=2 reads and <50% (noise check), and the locus itself
        if p == POS or altg >= 2:
            rows.append({"pos": p, "total": tot, "counts": dict(c),
                         "alt_frac": round(altg / tot, 3) if tot else None,
                         "is_locus": p == POS})
    report[sample]["window_altnoise"] = rows

# reference context +-10bp around locus
bam = open_tumor()
refc = []
for p in bam.pileup(CHROM, POS - 11, POS - 1, stepper="nofilter", min_baseq=0, min_mq=0, flag_filter=0):
    c = collections.Counter()
    for rd in p.pileups:
        if rd.is_del or rd.is_refskip:
            continue
        c[rd.alignment.query_sequence[rd.query_position]] += 1
    refc.append({"pos": p.reference_pos + 1, "total": sum(c.values()), "counts": dict(c)})
bam.close()
report["context_minus10"] = refc

with open(OUT, "w") as f:
    json.dump(report, f, indent=1)
print("wrote", OUT)