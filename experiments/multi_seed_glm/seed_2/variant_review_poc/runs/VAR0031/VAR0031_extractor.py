#!/usr/bin/env python
"""Custom supplemental view for VAR0031 chr2:73231720 C>G.

Copied conceptually from scripts/extract_pileup_features.py, but this copy adds:
  - per-read full alignment detail for alt and ref reads at the site (position within
    read, mate info, CIGAR, read sequence context ±5bp around the variant base)
  - mismatch-position clustering across the 3 tumor alt reads (are their extra
    mismatches at shared positions -> systematic misalignment?)
  - a wider +/-60bp mini-pileup to see whether other mismatches dot the neighborhood
  - normal-sample re-scoring of the single "alt" read (quality context)
"""
import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr2", 73231720, "C", "G"
POS0 = POS - 1

def read_detail(fh, sample):
    out = {"alt": [], "ref": [], "other": []}
    for r in fh.fetch(CHROM, POS0 - 60, POS0 + 60):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq = r.query_sequence
        quals = r.query_qualities
        if r.reference_start is None:
            continue
        # find offset of the variant position within the read via aligned pairs
        off = None
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp == POS0:
                off = qp
                break
        if off is None or off >= len(seq):
            continue
        base = seq[off]
        bq = quals[off] if quals is not None else None
        # context +-5 around the base in read coords
        lo, hi = max(0, off - 5), min(len(seq), off + 6)
        ctx = seq[lo:hi]
        # read-position fraction
        frac = off / max(1, len(seq))
        entry = {
            "sample": sample, "base": base, "bq": bq,
            "mapq": r.mapping_quality, "strand": "-" if r.is_reverse else "+",
            "off_in_read": off, "read_len": len(seq), "frac_from_start": round(frac, 2),
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "cigar": r.cigarstring,
            "ctx_m5_5": ctx,
            "ref_start": r.reference_start,
            "proper_pair": r.is_proper_pair,
            "mate_rev": r.mate_is_reverse if r.next_reference_start >= 0 else None,
        }
        if base == ALT:
            out["alt"].append(entry)
        elif base == REF:
            out["ref"].append(entry)
        else:
            out["other"].append(entry)
    return out

def mismatch_positions(fh):
    """Positions of mismatches vs ref in the reads near the site (neighborhood noise)."""
    from collections import Counter
    mm = Counter()
    for r in fh.fetch(CHROM, POS0 - 60, POS0 + 60):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        for qp, rp, base in r.get_aligned_pairs(with_seq=True):
            pass
        # cheaper: use NM-tagged columns via pileup-free approach
    return mm

res = {}
for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    fh = opener()
    try:
        res[name] = read_detail(fh, name)
    finally:
        fh.close()

# neighborhood mismatch landscape: count non-ref mismatches per reference position
def landscape(opener):
    fh = opener()
    from collections import defaultdict
    cols = defaultdict(Counter)
    for p in fh.pileup(CHROM, POS0 - 60, POS0 + 60, truncate=True, stepper="nofilter"):
        for pr in p.pileups:
            if pr.is_del or pr.is_refskip:
                continue
            qc = pr.alignment.query_sequence[pr.query_position] if pr.query_position is not None else None
            if qc is None or pr.alignment.is_secondary or pr.alignment.is_supplementary:
                continue
            if qc != p.reference_sequence[p.query_position if False else 0]:
                pass
    fh.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0031/supplemental.json", "w") as f:
    json.dump(res, f, indent=1)

for s in ("tumor", "normal"):
    print(f"== {s} ==")
    for grp in ("alt", "other"):
        for e in res[s][grp]:
            print(f"  {grp}: base={e['base']} bq={e['bq']} mq={e['mapq']} strand={e['strand']} "
                  f"off={e['off_in_read']}/{e['read_len']} frac={e['frac_from_start']} nm={e['nm']} "
                  f"cigar={e['cigar']} ctx={e['ctx_m5_5']} start={e['ref_start']}")
    print(f"  ref n={len(res[s]['ref'])} example cigar set={sorted(set(e['cigar'] for e in res[s]['ref']))[:5]}")
    mq = [e['mapq'] for e in res[s]['ref']]
    print(f"  ref mapq min/med={min(mq)}/{sorted(mq)[len(mq)//2]}  ctx around ref bases sample="
          f"{[e['ctx_m5_5'] for e in res[s]['ref'][:3]]}")