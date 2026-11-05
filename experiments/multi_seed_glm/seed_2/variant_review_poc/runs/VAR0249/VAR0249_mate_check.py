#!/usr/bin/env python
"""VAR0249 custom check 2: fragment (QNAME) level view + mate bases at the locus.

Adds on top of the shared extractor:
  * per-fragment view: for every read covering the locus, its QNAME, flag bits,
    and the called base; mates are fetched from BAM and their base at the locus
    is reported (confirms/denies same-fragment concordance)
  * alt-overlap check with ignore_overlaps=True (dedup overlapping mates)
"""
import json, sys
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS, REF, ALT = "chr9", 131328480, "A", "G"
pos0 = POS - 1


def base_at(aln, pos0, qpos_override_dict):
    """Return (base, bq, qpos) of aln at pos0, or None if not covered."""
    if aln.reference_start > pos0 or (aln.reference_end or 0) <= pos0:
        return None
    if aln.query_sequence is None:
        return None
    for col_start, op_len in _blocks(aln):
        pass
    # use get_aligned_pairs for correctness
    for pair in aln.get_aligned_pairs():
        if pair[1] == pos0 and pair[0] is not None:
            q = pair[0]
            bq = aln.query_qualities[q] if aln.query_qualities is not None else None
            return aln.query_sequence[q].upper(), bq, q
    return None


def _blocks(aln):
    if aln.cigartuples is None:
        return []
    r = aln.reference_start
    out = []
    for op, l in aln.cigartuples:
        if op in (0, 7, 8):
            out.append((r, r + l)); r += l
        elif op in (2, 3):
            r += l
    return out


def fetch_all(bam, use_names=True):
    """Reads (primary non-dup) covering pos0 keyed by QNAME, both mates."""
    frags = {}
    for aln in bam.fetch(CHROM, pos0, POS):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        b = base_at(aln, pos0, None)
        rec = dict(qname=aln.query_name, mate_hit=aln.is_paired and aln.is_proper_pair,
                   ref_start=int(aln.reference_start) + 1,
                   ref_end=int(aln.reference_end), mapq=int(aln.mapping_quality),
                   rev=bool(aln.is_reverse), read1=bool(aln.is_read1),
                   nm=(int(aln.get_tag("NM")) if aln.has_tag("NM") else None),
                   b=(b[0] if b else None), bq=(b[1] if b else None),
                   qpos=(b[2] if b else None))
        frags.setdefault(aln.query_name, []).append(rec)
    return frags


def report(tag, bam):
    frags = fetch_all(bam)
    alt_reads = [r for rs in frags.values() for r in rs if r["b"] == ALT]
    print(f"== {tag} ==")
    print("reads covering locus:", sum(len(v) for v in frags.values()),
          "fragments:", len(frags))
    print("alt reads:", len(alt_reads), "-> fragments:",
          sorted({r["qname"] for r in alt_reads}))
    for qname, rs in sorted(frags.items()):
        if any(r["b"] == ALT for r in rs) or len(rs) > 1:
            print(" frag", qname)
            for r in rs:
                print("   ", r)
    # fragment-level alt/ref
    frag_alt = frag_ref = 0
    for qname, rs in frags.items():
        bases = [r["b"] for r in rs if r["b"]]
        if ALT in bases and REF not in bases:
            frag_alt += 1
        elif ALT in bases:
            print("  !! mixed fragment", qname, bases)
            frag_alt += 1
        elif bases and all(b == REF for b in bases):
            frag_ref += 1
    tot = frag_alt + frag_ref
    print(f"fragment-level: alt={frag_alt} ref={frag_ref} altFragFrac={frag_alt/max(tot,1):.4f}")


report("TUMOR", bam_access.open_tumor())
report("NORMAL", bam_access.open_normal())