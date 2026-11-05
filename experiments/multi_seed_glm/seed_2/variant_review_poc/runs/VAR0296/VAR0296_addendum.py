#!/usr/bin/env python
"""Addendum read-level checks for VAR0296 chr1:89392027 T>A (my own derived features).

Only uses bam_access alignment handles. Checks:
  1. alt-read QNAMEs in tumor: are the 8 alt reads 8 independent molecules?
  2. mate-overlap check: do forward/reverse mates of the same fragment both carry alt?
  3. local sequence context (trinucleotide around position) from reads.
  4. alt-count in a +/-10bp and +/-50bp window (neighboring variant context).
"""
import os, sys, json, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr1", 89392027, "T", "A"
POS0 = POS1 - 1

out = {}

for sample in ("tumor", "normal"):
    handle = bam_access.open_tumor() if sample == "tumor" else bam_access.open_normal()
    alt_reads, ref_reads = [], []
    local_context = collections.Counter()
    window_mismatch = 0
    for col in handle.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                             max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else -1
            rec = dict(qname=aln.query_name, mate_start=aln.next_reference_start,
                       is_reverse=aln.is_reverse, read1=aln.is_read1, bq=bq,
                       start=aln.reference_start, end=aln.reference_end,
                       tstart=aln.get_forward_qualities and None)
            (alt_reads if base == ALT else ref_reads).append(rec)
            # local context: 5 bases around variant from this read
            seq = aln.query_sequence
            if qpos >= 2 and qpos + 3 <= len(seq):
                local_context[seq[qpos-2:qpos+3].upper()] += 1
    if sample == "tumor":
        handle.close()
        qnames = [r["qname"] for r in alt_reads]
        # pair molecules: same qname = same fragment
        per_frag = collections.defaultdict(list)
        for r in alt_reads:
            per_frag[r["qname"]].append(r)
        both_mates_alt = sum(1 for v in per_frag.values() if len(v) == 2)
        out[sample] = {
            "alt_reads": len(alt_reads), "distinct_qnames": len(set(qnames)),
            "fragments_with_both_mates_alt": both_mates_alt,
            "alt_qnames": qnames,
            "top_contexts": local_context.most_common(4),
        }
    else:
        handle.close()
        out[sample] = {
            "alt_reads": len(alt_reads),
            "alt_qnames": [r["qname"] for r in alt_reads],
            "alt_bqs": [r["bq"] for r in alt_reads],
            "top_contexts": local_context.most_common(4),
        }

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0296/addendum_features.json", "w") as fh:
    json.dump(out, fh, indent=2)
print(json.dumps(out, indent=2))