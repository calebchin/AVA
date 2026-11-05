#!/usr/bin/env python
"""Custom read-level views for VAR0137 chr15:66390385 C>G (my own analysis copy).

Extra features beyond the shared extractor:
  - local sequence context (consensus from reads, +/-10bp) to spot homopolymer/rep
  - identity of the 'other' base(s) in tumor
  - distinct QNAME (fragment) count among alt reads + mate overlap awareness
  - per-read check that each alt read's ONLY mismatch is the variant position
    (vs local read-consensus reference), and location of any extra mismatches
  - neighborhood mismatch burden (mismatch rate per position, +/-25bp window)
    for alt reads vs ref reads (context misalignment signature)
  - low-sensitivity alt scan in NORMAL (any base != ref at all base qualities)
Writes /Volumes-agnostic JSON to <workdir>/custom_evidence.json (print only).
"""
import json, os, sys, collections, statistics as st

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr15", 66390385, "C", "G"
POS0 = POS1 - 1
FLANK = 25

def fetch_reads(bam, chrom, start0, end0):
    out = []
    for aln in bam.fetch(chrom, start0, end0):
        out.append(aln)
    return out

def pileup_col(bam, chrom, pos0, maxd=1_000_000):
    """Return list of (aln, qpos) at pos0, no filters."""
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=maxd, min_base_quality=0,
                          ignore_overlaps=False):
        if col.reference_pos == pos0:
            return [(pr.alignment, pr.query_position) for pr in col.pileups]
    return []

def local_consensus(bam):
    """Per-position consensus base over primary reads in [POS0-FLANK, POS0+FLANK]."""
    reads = [a for a in fetch_reads(bam, CHROM, POS0 - FLANK, POS0 + FLANK + 1)]
    reads = [a for a in reads if not (a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail)]
    cons = {}
    for a in reads:
        if a.query_sequence is None:
            continue
        for qpos, rpos in a.get_aligned_pairs(matches_only=True):
            if POS0 - FLANK <= rpos <= POS0 + FLANK:
                b = a.query_sequence[qpos].upper()
                cons.setdefault(rpos, collections.Counter())[b] += 1
    return {p: c.most_common(1)[0][0] for p, c in sorted(cons.items())}, reads, cons

def analyze(bam, sample):
    cons, reads, rawcons = local_consensus(bam)
    refctx = "".join(cons.get(POS0 + d, "?") for d in range(-10, 11))
    col = [(a, q) for a, q in pileup_col(bam, CHROM, POS0)]
    prim = []
    for a, q in col:
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        if q is None:
            continue
        prim.append((a, q))
    alt = [(a, q) for a, q in prim if a.query_sequence[q].upper() == ALT]
    ref = [(a, q) for a, q in prim if a.query_sequence[q].upper() == REF]
    oth = [(a, q, a.query_sequence[q].upper()) for a, q in prim
           if a.query_sequence[q].upper() not in (REF, ALT)]

    # fragment structure: distinct QNAMEs among alt reads
    qnames = [a.query_name for a, _ in alt]
    frag_counts = collections.Counter(qnames)
    dup_qnames = {q for q, c in frag_counts.items() if c > 1}

    # per-alt-read mismatch profile vs local consensus (excluding variant position)
    per_read = []
    extra_mismatch_pos = collections.Counter()
    for a, q in alt:
        mism = []
        for qp, rp in a.get_aligned_pairs(matches_only=True):
            if qp is None or rp is None:
                continue
            if rp == POS0:
                continue
            if POS0 - FLANK <= rp <= POS0 + FLANK:
                cb = cons.get(rp)
                if cb and a.query_sequence[qp].upper() != cb:
                    mism.append(rp)
        for rp in mism:
            extra_mismatch_pos[rp] += 1
        per_read.append(dict(name=a.query_name, strand="-" if a.is_reverse else "+",
                             nm=int(a.get_tag("NM")) if a.has_tag("NM") else None,
                             extra_mismatches_local=mism))

    # neighborhood mismatch burden: alt reads vs ref reads, positions +/-25bp
    def burden(group):
        tot = 0
        mm = 0
        for a, q in group:
            for qp, rp in a.get_aligned_pairs(matches_only=True):
                if qp is None or rp is None:
                    continue
                if POS0 - FLANK <= rp <= POS0 + FLANK:
                    tot += 1
                    cb = cons.get(rp)
                    if cb and a.query_sequence[qp].upper() != cb:
                        if rp == POS0:
                            continue
                        mm += 1
        return round(mm / tot, 5) if tot else None, mm, tot

    alt_burden = burden(alt)
    ref_burden = burden(ref)

    # NORMAL-style alt scan: any non-ref base anywhere (raw, incl. low BQ)
    raw_bases = collections.Counter()
    for a, q in col:
        if q is not None and a.query_sequence is not None:
            raw_bases[a.query_sequence[q].upper()] += 1

    return dict(sample=sample,
                consensus_ref_context_10bp=refctx,
                other_bases_observed=[o[2] for o in oth],
                other_base_bq=[int(a.query_qualities[q]) if a.query_qualities else None for a, q, _ in oth],
                alt_reads=len(alt),
                alt_distinct_qnames=len(set(qnames)),
                alt_qnames_with_both_mates_here=len(dup_qnames),
                alt_extra_mismatch_reads_local=sum(1 for r in per_read if r["extra_mismatches_local"]),
                alt_extra_mismatch_positions=dict(extra_mismatch_pos),
                per_read_nm_consistency=sorted({r["nm"] for r in per_read}),
                alt_read_local_mismatch_burden=alt_burden,
                ref_read_local_mismatch_burden=ref_burden,
                raw_base_counts_at_site=dict(raw_bases),
                alt_read_table=per_read[:50])

out = {}
for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    try:
        out[name] = analyze(bam, name)
    finally:
        bam.close()

print(json.dumps(out, indent=2))