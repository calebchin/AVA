#!/usr/bin/env python
"""Extra read-level checks for VAR0052, run inside the assigned working dir.
Uses bam_access (shared, read-only) to inspect: ref-read NM background, full
mismatch patterns of alt reads (any extra mismatches besides the locus?), and
background error counts of the ALT base among ref reads."""
import os, sys, json, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr17", 73387878, "G", "T"
POS0 = POS1 - 1

def reads_at(bam):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            qpos = pr.query_position
            if qpos is None or a.query_sequence is None:
                continue
            nm = None
            try:
                nm = int(a.get_tag("NM"))
            except KeyError:
                pass
            out.append(dict(a=a, qpos=qpos, base=a.query_sequence[qpos].upper(),
                            nm=nm, name=a.query_name))
    return out

# reference sequence context via pysam get_reference_sequence if available
def refbase(a, refpos0):
    try:
        seq = a.get_reference_sequence()
        if seq:
            return seq[refpos0 - a.reference_start].upper()
    except Exception:
        pass
    return None

report = {}
for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    reads = reads_at(bam)
    refreads = [r for r in reads if r["base"] == REF]
    altreads = [r for r in reads if r["base"] == ALT]
    other = [r for r in reads if r["base"] not in (REF, ALT)]
    nms_ref = [r["nm"] for r in refreads if r["nm"] is not None]
    nms_alt = [r["nm"] for r in altreads if r["nm"] is not None]
    rep = dict(depth=len(reads), n_ref=len(refreads), n_alt=len(altreads), n_other=len(other),
               nm_ref=dict(n=len(nms_ref), med=st.median(nms_ref) if nms_ref else None,
                           max=max(nms_ref) if nms_ref else None,
                           mean=round(st.mean(nms_ref), 2) if nms_ref else None),
               nm_alt=dict(n=len(nms_alt), med=st.median(nms_alt) if nms_alt else None),
               other_bases=[r["base"] for r in other])
    # full mismatch profile of each alt read: all positions where read differs from reference
    alt_detail = []
    for r in altreads:
        a = r["a"]
        pairs = a.get_aligned_pairs(matches_only=True)
        mism = []
        for rp, qp in pairs:
            try:
                rseq = a.get_reference_sequence()
            except Exception:
                rseq = None
            if rseq is None:
                continue
            idx = rp - a.reference_start
            if 0 <= idx < len(rseq) and rseq[idx].upper() != a.query_sequence[qp].upper():
                mism.append(dict(rp=rp + 1, ref=rseq[idx].upper(),
                                 alt=a.query_sequence[qp].upper(),
                                 bq=int(a.query_qualities[qp]) if a.query_qualities else None))
        is_variant = sum(1 for m in mism if m["rp"] == POS1)
        others = [m for m in mism if m["rp"] != POS1]
        alt_detail.append(dict(name=r["name"], nm=r["nm"], strand="-" if a.is_reverse else "+",
                               mapq=int(a.mapping_quality),
                               start=a.reference_start + 1,
                               mate_start=(a.next_reference_start + 1) if a.next_reference_start >= 0 else None,
                               mate_same_locus=(abs((a.next_reference_start + 1) - (a.reference_start + 1)) < 400) if a.next_reference_start >= 0 else None,
                               n_mismatch_total=len(mism), variant_in_mismatches=is_variant,
                               other_mismatches=others))
    rep["alt_read_detail"] = alt_detail
    report[label] = rep
    bam.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0052/evidence_extra.json", "w") as f:
    json.dump(report, f, indent=2)
print(json.dumps(report, indent=2))