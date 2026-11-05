#!/usr/bin/env python
"""Custom deep-dive for VAR0288 chr2:7329172 C>T. Derived from the shared extractor
copy; adds: per-read cycle position, read/mate names & coordinates, template length,
mate overlap check, CIGAR detail, and a context window (ref/alt counts at
neighboring positions) for tumor and normal."""
import json, sys, os
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr2", 7329172
POS0 = POS1 - 1
REF, ALT = "C", "T"

def dump_reads(bam, label, pos0):
    rows = []
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            qpos = pr.query_position
            base = bq = None
            if qpos is not None and a.query_sequence is not None:
                base = a.query_sequence[qpos].upper()
                bq = int(a.query_qualities[qpos]) if a.query_qualities is not None else None
            try:
                nm = int(a.get_tag("NM"))
            except KeyError:
                nm = None
            try:
                nm_tag = a.get_tag("NM")
            except KeyError:
                nm_tag = None
            rows.append(dict(
                sample=label, base=base, bq=bq, qpos=qpos, mapq=int(a.mapping_quality),
                rev=bool(a.is_reverse), name=a.query_name,
                rstart=int(a.reference_start), rend=int(a.reference_end),
                cigar=a.cigarstring if a.cigartuples is not None else None,
                nm=nm, mate_start=(int(a.next_reference_start) if a.next_reference_start is not None else None),
                mate_chr=(a.next_reference_id if a.is_paired else None),
                tlen=int(a.template_length) if a.template_length is not None else None,
                dup=bool(a.is_duplicate), sec=bool(a.is_secondary), supp=bool(a.is_supplementary),
                flag=a.flag, length=(a.query_length or (len(a.query_sequence) if a.query_sequence else None)),
            ))
    return rows

t = dump_reads(bam_access.open_tumor(), "tumor", POS0)
n = dump_reads(bam_access.open_normal(), "normal", POS0)

out = {}
out["tumor_alt_reads"] = [r for r in t if r["base"] == ALT]
out["tumor_ref_reads"] = [r for r in t if r["base"] == REF]
out["tumor_other_reads"] = [r for r in t if r["base"] not in (REF, ALT)]
out["normal_alt_reads"] = [r for r in n if r["base"] == ALT]
out["normal_other"] = [r for r in n if r["base"] not in (REF, ALT)]

# Context: per-position counts within +/-10 bp of the locus (tumor), using pileup
def context(bam, label, lo, hi):
    ctx = {}
    for col in bam.pileup(CHROM, lo - 1, hi, stepper="nofilter", max_depth=1_000_000, min_base_quality=0):
        p = col.reference_pos + 1
        counts = {}
        for pr in col.pileups:
            a = pr.alignment
            q = pr.query_position
            if q is None or a.query_sequence is None:
                continue
            b = a.query_sequence[q].upper()
            counts[b] = counts.get(b, 0) + 1
        if any(k != "N" for k in counts) and sum(counts.values()) > 0:
            ctx[p] = counts
    return {label: ctx}

out["tumor_context_p10"] = context(bam_access.open_tumor(), "tumor", POS1 - 10, POS1 + 10)
out["normal_context_p10"] = context(bam_access.open_normal(), "normal", POS1 - 10, POS1 + 10)

# Mate overlap check for alt reads: do any two alt reads share read name / fragment?
alt_t = out["tumor_alt_reads"]
names = [r["name"] for r in alt_t]
out["alt_readnames"] = names
out["alt_unique_names"] = len(set(names))
# qpos (cycle) for alt reads
out["alt_qpos_list"] = [r["qpos"] for r in alt_t]

json.dump(out, open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0288/deep_dive.json", "w"), indent=2)

print("TUMOR ALT READS:")
for r in out["tumor_alt_reads"]:
    print(json.dumps(r))
print("TUMOR alt read names:", names, "unique:", len(set(names)))
print("NORMAL ALT READS:", out["normal_alt_reads"])
print("NORMAL other bases:", [(r["base"], r["bq"]) for r in out["normal_other"]])
print("TUMOR other bases:", [(r["base"], r["bq"], r["mapq"]) for r in out["tumor_other_reads"]])
print("Alt qpos (cycle):", out["alt_qpos_list"])
print()
print("TUMOR context +/-10bp:")
for p in sorted(out["tumor_context_p10"]["tumor"], key=lambda x: (int(x))):
    print(p, out["tumor_context_p10"]["tumor"][p])
print("NORMAL context +/-10bp:")
for p in sorted(out["normal_context_p10"]["normal"], key=lambda x: (int(x))):
    print(p, out["normal_context_p10"]["normal"][p])