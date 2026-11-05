#!/usr/bin/env python
"""Clean fragment-level dump for VAR0111: for each qname covering the locus,
show every alignment (flag, start, cigar) and the base/quality at the locus.
Also: local 50bp sequence context from tumor reads to check pileup context noise.
"""
import os, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr1", 28190250, "G", "A"
POS0 = POS1 - 1
HERE = os.path.dirname(os.path.abspath(__file__))


def base_at(aln, pos0):
    for q, r in aln.get_aligned_pairs():
        if r == pos0:
            if q is None:
                return None, None
            b = aln.query_sequence[q].upper() if aln.query_sequence else None
            bq = int(aln.query_qualities[q]) if aln.query_qualities else None
            return b, bq
    return None, None


def dump(bam, tag):
    cov = {}
    for aln in bam.fetch(CHROM, POS0 - 200, POS0 + 200):
        b, bq = base_at(aln, POS0)
        if b is None:
            b, bq = "(del/skip)", None
        cigar = aln.cigarstring or ""
        cov.setdefault(aln.query_name, []).append(dict(
            b=b, bq=bq, start=int(aln.reference_start),
            rev=aln.is_reverse, read1=aln.is_read1,
            dup=aln.is_duplicate, sec=aln.is_secondary, supp=aln.is_supplementary,
            mate_start=(int(aln.next_reference_start) if aln.next_reference_start is not None else None),
            mate_rev=aln.mate_is_reverse, proper=aln.is_proper_pair,
            cigar=cigar, mapq=aln.mapping_quality,
        ))
    print(f"===== {tag.upper()} =====")
    # summarize: qname -> list of entries across all alignments
    alt_q = [q for q, v in cov.items() if any(e["b"] == ALT for e in v)]
    print(f"-- qnames with >=1 ALT-carrying alignment: {len(alt_q)}")
    for q in sorted(alt_q):
        for e in cov[q]:
            tag2 = "ALT" if e["b"] == ALT else str(e["b"])
            print(f"  {q} base={tag2} bq={e['bq']} start={e['start']} rev={e['rev']} "
                  f"read1={e['read1']} mateStart={e['mate_start']} mateRev={e['mate_rev']} "
                  f"proper={e['proper']} dup/sec/supp={e['dup']}/{e['sec']}/{e['supp']} "
                  f"mapq={e['mapq']} cigar={e['cigar']}")
    # ref-carrying qnames that also have an ALT-bearing mate coverage? cross-check
    # local base counts at locus using only primary non-dup alignments
    c = collections.Counter()
    c2 = collections.Counter()
    for aln in bam.fetch(CHROM, POS0, POS0 + 1):
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
            continue
        b, bq = base_at(aln, POS0)
        c[b] += 1
        if bq is not None and bq >= 30:
            c2[b] += 1
    print(" locus bases (primary, BQ>=0):", dict(c), " BQ>=30:", dict(c2))


for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    dump(bam, name)
    bam.close()