#!/usr/bin/env python
"""VAR0177 extra-feature probe (my own copy of the workflow; reads via bam_access).

Adds, vs the shared extractor:
  - NM distribution of REF reads (misalignment background on ref arm)
  - indel/cigar anomalies (I/D) and any other mismatch positions within alt reads
    across a +/-10bp window (local realignment noise)
  - per-read relative offset along the read (cycle position proxy) and read length
  - sequence context +/-5bp around the locus from aligned reads
"""
import os, sys, json, statistics as st
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr22", 16031389, "G", "A"
POS0 = POS1 - 1
WIN = 10
W0, W1 = POS0 - WIN, POS0 + WIN + 1

def probe(bam, name):
    ref_reads, alt_reads = [], []
    other_mismatch_cols = Counter()      # per-alt-read mismatches at other columns in window
    indel_reads = {"ref": 0, "alt": 0}
    for col in bam.pileup(CHROM, W0, W1, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            is_alt = (qpos is not None and col.reference_pos == POS0
                      and aln.query_sequence is not None
                      and aln.query_sequence[qpos].upper() == ALT)
            bucket = alt_reads if is_alt else ref_reads
            key = "alt" if is_alt else "ref"
            ind = sum(l for op, l in (aln.cigartuples or []) if op in (1, 2))
            if col.reference_pos == POS0:
                r = dict(key=key, strand="-" if aln.is_reverse else "+", mapq=aln.mapping_quality)
                if qpos is not None:
                    qlen = aln.query_length or len(aln.query_sequence)
                    r["offset"] = round(qpos / (qlen - 1), 3)
                    r["qlen"] = qlen
                try:
                    r["nm"] = int(aln.get_tag("NM"))
                except KeyError:
                    r["nm"] = None
                if ind:
                    r["indel"] = ind
                bucket.append(r)
            elif is_alt and qpos is not None and aln.query_sequence is not None:
                # mismatch by this alt read at another window column
                if col.reference_pos >= 0:
                    try:
                        rbase = col.reference_sequence[col.reference_pos].upper()
                    except Exception:
                        rbase = None
                    if rbase and aln.query_sequence[qpos].upper() != rbase \
                       and not any(op in (1, 2) for _, colpos in (aln.cigartuples or [])
                                   if False):
                        other_mismatch_cols[col.reference_pos - POS0] += 1
    def nm_dist(rows):
        return dict(Counter((r["nm"] if r["nm"] is None else r["nm"]) for r in rows if "nm" in r))
    ctx = {"ref": {k: v for k, v in nm_dist(ref_reads).items()},
           "alt": {k: v for k, v in nm_dist(alt_reads).items()}}
    offsets = sorted(r["offset"] for r in alt_reads if "offset" in r)
    return {
        name: {
            "n_ref_reads": len(ref_reads), "n_alt_reads": len(alt_reads),
            "nm_dist_by_arm": ctx,
            "ref_reads_with_indel": sum(1 for r in ref_reads if r.get("indel")),
            "alt_reads_with_indel": sum(1 for r in alt_reads if r.get("indel")),
            "alt_offsets_along_read": offsets,
            "alt_other_window_mismatch_cols": dict(sorted(other_mismatch_cols.items())),
            "alt_strands": dict(Counter(r["strand"] for r in alt_reads)),
            "alt_mapq_sorted": sorted(r["mapq"] for r in alt_reads),
        }
    }

out = {}
for bam, nm in ((bam_access.open_tumor(), "tumor"), (bam_access.open_normal(), "normal")):
    out.update(probe(bam, nm))
out["context_9mer_alt_reads"] = None
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0177/context_probe.json", "w") as f:
    json.dump(out, f, indent=1)
print(json.dumps(out, indent=1))