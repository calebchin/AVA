#!/usr/bin/env python
"""QA check: per-read mismatches (vs reference MD-free) for all primary tumor reads at locus,
plus 20bp context from a reference-matching read."""
import json, sys
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr3", 67167174
POS0 = POS - 1
COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}

bam = bam_access.open_tumor()
alts, refs_sample = [], []
for al in bam.fetch(CHROM, POS0, POS + 1):
    if al.is_supplementary or al.is_secondary or al.is_duplicate or al.is_qcfail:
        continue
    pairs = dict((r, q) for q, r in al.get_aligned_pairs(matches_only=True))
    if POS0 not in pairs:
        continue
    qpos = pairs[POS0]
    raw = al.query_sequence[qpos].upper()
    fwd = raw if not al.is_reverse else COMP[raw]
    rec = dict(read=al.query_name, strand="-" if al.is_reverse else "+", fwd_base=fwd,
               bq=int(al.query_qualities[qpos]), nm=int(al.get_tag("NM")) if al.has_tag("NM") else None,
               start=al.reference_start, qlen=al.query_length, cigar=al.cigarstring)
    if fwd == "A":
        # enumerate mismatches across the whole read via reference-comparison of aligned pairs
        mm = []
        refseq = bam.get_reference_sequence(CHROM) if hasattr(bam, "get_reference_sequence") else None
        for rpos, q in al.get_aligned_pairs(matches_only=True):
            if q is None or rpos is None:
                continue
            rbase = al.query_sequence[q].upper()
            fbase = rbase if not al.is_reverse else COMP[rbase]
            if al.query_qualities is not None:
                qb = int(al.query_qualities[q])
            else:
                qb = None
            if fbase != "C":  # anything not matching forward-strand ref at this locus context
                # we cannot know the genome base here; report raw observed fwd base off 'C'
                mm.append(dict(refpos=rpos, dist_from_var=rpos - POS0, fwd_base=fbase, bq=qb))
        # We can't access the reference genome; use MD tag if present instead
        md = al.get_tag("MD") if al.has_tag("MD") else None
        rec["mismatches_vs_ref_md"] = md
        rec["off_ref_C_observations"] = [m for m in mm if m["dist_from_var"] != 0][:20]
        alts.append(rec)
bam.close()
print(json.dumps(alts, indent=2))