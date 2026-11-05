#!/usr/bin/env python
"""Custom per-read detail for VAR0072 chr7:6135306 C>T.
Adapted from the shared extractor; changes:
 - dump full alignment detail for each alt-supporting read (CIGAR, read length,
   mate coords, flanking 10bp query context and qualities around the variant)
 - dump tumor/normal read-length stats and nearby non-ref pileup (±10 bp)
 - no verdict: evidence only
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr7", 6135306, "C", "T"
POS0 = POS1 - 1


def scan(bam, pos0):
    """Single pass over the pileup column at pos0; returns (alt_details, misc, read_lens)."""
    alt_rows, read_lens, misc = [], [], collections.Counter()
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                misc["deletion_or_skip"] += 1
                continue
            qlen = aln.query_length if aln.query_length is not None else len(aln.query_sequence)
            read_lens.append(qlen)
            base = aln.query_sequence[qpos].upper()
            if base != ALT:
                continue
            qual = aln.query_qualities
            lo, hi = max(0, qpos - 10), min(qlen, qpos + 11)
            alt_rows.append(dict(
                name=aln.query_name,
                strand="-" if aln.is_reverse else "+",
                mapq=int(aln.mapping_quality),
                bq_alt=int(qual[qpos]) if qual is not None else None,
                end_dist=min(qpos, qlen - 1 - qpos),
                read_len=qlen,
                start=aln.reference_start,
                mate_start=aln.next_reference_start,
                cigar=aln.cigarstring,
                nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
                softclip=sum(l for op, l in (aln.cigartuples or []) if op == 4),
                dup=aln.is_duplicate,
                ctx=aln.query_sequence[lo:hi],
                qctx=[int(q) for q in qual[lo:hi]] if qual is not None else None,
                pos_in_ctx=qpos - lo,
            ))
    return alt_rows, misc, read_lens


for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    alt_rows, misc, read_lens = scan(bam, POS0)
    print(f"=== {label}: alt reads={len(alt_rows)} read_len(set)={sorted(set(read_lens))} misc={dict(misc)}")
    for r in alt_rows:
        print(json.dumps(r))
    if label == "tumor":
        print("--- ±10bp neighboring non-ref pileup (tumor) ---")
        for p in range(POS0 - 10, POS0 + 11):
            if p == POS0:
                continue
            for col in bam.pileup(CHROM, p, p + 1, truncate=True, stepper="nofilter",
                                  max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
                if col.reference_pos != p:
                    continue
                cnt = collections.Counter()
                for pr in col.pileups:
                    a = pr.alignment
                    qp = pr.query_position
                    if qp is None or a.query_sequence is None or qp >= len(a.query_sequence):
                        continue
                    cnt[a.query_sequence[qp].upper()] += 1
                nonref = {b: v for b, v in cnt.items() if b != REF}
                if nonref:
                    print(f"  {CHROM}:{p+1}  {dict(cnt)}")
    bam.close()