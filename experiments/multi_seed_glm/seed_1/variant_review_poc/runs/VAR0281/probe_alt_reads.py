#!/usr/bin/env python
"""Probe: per-alt-read mismatch detail + pileup read-length context at VAR0281."""
import sys, json, statistics as st
SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access

CHROM, POS0, REF, ALT = "chr10", 37507929, "C", "T"

bt = bam_access.open_tumor()

# --- read-length distribution across all primary reads at site
lens = {"alt": [], "ref": []}
alt_info = []
for col in bt.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                     max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        a = pr.alignment
        if a.is_secondary or a.is_supplementary or a.is_duplicate:
            continue
        qp = pr.query_position
        if qp is None or a.query_sequence is None:
            continue
        base = a.query_sequence[qp].upper()
        if base not in (REF, ALT):
            continue
        try:
            nm = int(a.get_tag("NM"))
        except KeyError:
            nm = None
        rec = dict(qname=a.query_name, base=base, len=len(a.query_sequence), nm=nm,
                   mapq=int(a.mapping_quality), rev=a.is_reverse,
                   ref_start=int(a.reference_start), mate_start=int(a.next_reference_start),
                   tlen=int(a.template_length)
                   )
        # mismatch positions across the whole read
        pairs = a.get_aligned_pairs(with_seq=True)
        diffs = []
        for qpos_i, rp, rbase in pairs:  # get_aligned_pairs yields (query_pos, ref_pos, ref_base)
            if rp is None or qpos_i is None or a.query_sequence is None:
                continue
            if qpos_i >= len(a.query_sequence):
                continue
            qb = a.query_sequence[qpos_i].upper()
            rb = (rbase or "N").upper()
            if rb in "ACGT" and qb != rb:
                diffs.append((rp - POS0, qb, rb, int(a.query_qualities[qpos_i]) if a.query_qualities else None))
        rec["mismatches_rel"] = diffs
        rec["nm_list_len"] = len(diffs)
        if base == ALT:
            rec["bq_at_site"] = int(a.query_qualities[qp])
            rec["qpos"] = qp
            alt_info.append(rec)
        else:
            lens["ref"].append(len(a.query_sequence))

print("READ LENGTHS among ref reads at site: median", st.median(lens["ref"]),
      "min", min(lens["ref"]), "max", max(lens["ref"]))
import collections
print("ref read length histogram:", dict(collections.Counter(lens["ref"])))
print()
print("ALT READS full detail:")
print(json.dumps(alt_info, indent=1))
bt.close()