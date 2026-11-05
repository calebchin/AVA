#!/usr/bin/env python
"""Custom context probe for VAR0096 (extra view; not the shared script).

Uses each read's MD tag (pysam get_aligned_pairs(with_seq=True)) so no reference
FASTA is needed. Reports every non-ref mismatch in a +/-50bp window of TUMOR and
NORMAL (position, observed base, read count, mean BQ, MQ range, how many of the
reads carrying it also carry the chr17:52606256 A), plus the candidate itself.
Goal: is the locus isolated, or part of a local misalignment/error cluster?
"""
import os, sys, json
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM = "chr17"
POS1 = 52606256
POS0 = POS1 - 1
ALT = "A"
WIN = 50


def probe(bam, label):
    mm = {}
    depth = {d: 0 for d in range(POS0 - WIN, POS0 + WIN + 1)}
    alt_read_names = set()
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos == POS0:
            for pr in col.pileups:
                aln = pr.alignment
                if pr.query_position is None or aln.query_sequence is None:
                    continue
                if aln.query_sequence[pr.query_position].upper() == ALT:
                    alt_read_names.add(aln.query_name)
    n_reads = 0
    for aln in bam.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1):
        if aln.is_unmapped or aln.query_sequence is None:
            continue
        n_reads += 1
        try:
            pairs = aln.get_aligned_pairs(with_seq=True)
        except Exception:
            continue
        for rp, qp, refb in pairs:
            if rp is None or qp is None:
                continue
            if rp < POS0 - WIN or rp > POS0 + WIN:
                continue
            refb = refb.upper()
            base = aln.query_sequence[qp].upper()
            if rp == POS0 and base == ALT:
                continue
            if refb in "NX":
                continue
            if base != refb:
                bq = int(aln.query_qualities[qp]) if aln.query_qualities is not None else -1
                mq = int(aln.mapping_quality)
                e = mm.setdefault((rp, refb, base), [])
                e.append((bq, mq, aln.query_name in alt_read_names))
    print(f"== {label} ==")
    recs = []
    for (rp, refb, base), obs in sorted(mm.items()):
        bqs = [b for b, m, is_alt in obs]
        mqs = [m for b, m, is_alt in obs]
        nalt = sum(1 for b, m, is_alt in obs if is_alt)
        recs.append(dict(pos=rp + 1, offset=rp - POS0, ref=refb, obs=base, n=len(obs),
                         bq_mean=round(sum(bqs) / len(bqs), 1),
                         mq_min=min(mqs), mq_max=max(mqs),
                         carried_by_alt_reads=nalt))
    for r in recs:
        print(json.dumps(r))
    print(f"reads scanned in window: {n_reads}; alt-bearing read names at locus: {sorted(alt_read_names)}; "
          f"distinct mismatch positions in window: {len(mm)}")
    return recs


def main():
    for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        probe(bam, label)
        bam.close()


if __name__ == "__main__":
    main()