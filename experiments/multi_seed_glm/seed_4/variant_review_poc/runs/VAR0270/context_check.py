#!/usr/bin/env python
"""VAR0270 supplementary context check.

Modified copy of the shared extractor logic (bam_access used identically);
adds, around chr5:31468784 (+/-15bp):
  - consensus reference base per position (from tumor pileup)
  - indel pileup events in the window (tumor + normal)
  - mismatch (non-consensus base) counts and mean BQ, split into reads that
    carry the ALT vs reads that carry REF at the locus (tumor)
"""

import json, os, sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr5", 31468784, "A", "G"
POS0 = POS1 - 1
LO, HI = POS0 - 15, POS0 + 15
HERE = os.path.dirname(os.path.abspath(__file__))


def pileup(bam):
    for col in bam.pileup(CHROM, LO, HI, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if p is not None and LO <= p <= HI:
            yield col


def scan(bam):
    consensus = {}
    for col in pileup(bam):
        c = {}
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary:
                continue
            if pr.query_position is not None and aln.query_sequence is not None:
                b = aln.query_sequence[pr.query_position].upper()
                c[b] = c.get(b, 0) + 1
            if pr.indel:
                ind = c
        if c:
            consensus[col.reference_pos] = max(c, key=c.get)

    indels = []
    carriers = {}            # key -> base at locus
    mism = {"alt": {}, "ref": {}, "unknown": {}}   # cls -> {pos: [bq]}
    for col in pileup(bam):
        p = col.reference_pos
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            key = (aln.query_name, aln.reference_start)
            if pr.indel:
                indels.append({"refpos": p, "delta": int(pr.indel),
                               "name": aln.query_name, "start": aln.reference_start,
                               "allele": carriers.get(key, "unknown")})
            if pr.query_position is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[pr.query_position].upper()
            if p == POS0:
                carriers[key] = b
                continue
            exp = consensus.get(p)
            if exp is None or b == exp:
                continue
            bq = int(aln.query_qualities[pr.query_position]) if aln.query_qualities is not None else None
            cls = "unknown" if key not in carriers else ("alt" if carriers[key] == ALT else "ref")
            mism[cls].setdefault(p, []).append(bq)
    n_alt = sum(1 for v in carriers.values() if v == ALT)
    n_ref = sum(1 for v in carriers.values() if v == REF)
    n_oth = len(carriers) - n_alt - n_ref
    return {
        "consensus_bases": {str(p + 1): consensus[p] for p in sorted(consensus)},
        "carriers": {"alt": n_alt, "ref": n_ref, "other": n_oth},
        "indel_events": indels,
        "mismatch_by_pos": {
            cls: {str(p + 1): {"n": len(v), "mean_bq": (round(sum(v) / len(v), 1) if v and all(x is not None for x in v) else None)}
                  for p, v in sorted(d.items())}
            for cls, d in mism.items()},
    }


def main():
    bt = bam_access.open_tumor()
    t = scan(bt); bt.close()
    bn = bam_access.open_normal()
    n = scan(bn); bn.close()
    out = {"window": "chr5:%d-%d" % (LO + 1, HI + 1), "tumor": t, "normal": n}
    with open(os.path.join(HERE, "context_check.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()