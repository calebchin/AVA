#!/usr/bin/env python
"""VAR0085 supplementary view v2 (custom, workdir only).

Collects all primary reads at the center, splits REF/ALT, aggregates NM tags for
both, and maps MD-derived mismatch offsets on ALT reads to reference positions to
see whether the candidate sits inside a local mismatch cluster.
"""
import sys, json, collections, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, POS0, REF, ALT = "chr10", 39329718, 39329717, "A", "T"

def parse_md(md):
    """Return list of 0-based offsets (within read) with mismatches, from MD tag."""
    out, i = [], 0
    num = ""
    for ch in md:
        if ch.isdigit():
            num += ch
        else:
            i += int(num or 0)
            if ch in "ACGTNacgtn":
                out.append(i)
            elif ch == "^":
                pass
            i += 1
            num = ""
        if ch in "ACGTNacgtn":
            pass
    # simpler re-walk
    out, i, num = [], 0, ""
    j = 0
    while j < len(md):
        ch = md[j]
        if ch.isdigit():
            num += ch
        else:
            i += int(num or "0"); num = ""
            if ch == "^":
                j += 1
                while j < len(md) and md[j].isalpha():
                    j += 1
                continue  # deletion
            if j < len(md) and md[j] in "ACGTN":
                out.append(i)
            i += 1
        j += 1
    return out

bam = bam_access.open_tumor()
rows = []
for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                      max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        qpos = pr.query_position
        if qpos is None or aln.query_sequence is None:
            continue
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            nm = None
        try:
            md = str(aln.get_tag("MD"))
        except KeyError:
            md = None
        try:
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities else None
        except Exception:
            bq = None
        rows.append(dict(name=aln.query_name, base=aln.query_sequence[qpos].upper(),
                         strand="R" if aln.is_reverse else "F", nm=nm, md=md, bq=bq,
                         start=int(aln.reference_start) + 1, qpos=qpos))
bam.close()

ref_r = [r for r in rows if r["base"] == REF]
alt_r = [r for r in rows if r["base"] == ALT]

def agg(vals):
    h = dict(sorted(collections.Counter(vals).items()))
    return dict(n=len(vals), mean=round(st.mean(vals), 2), median=st.median(vals),
                min=min(vals), max=max(vals),
                hist={str(k): v for k, v in h.items()}) if vals else dict(n=len(vals))

alt_detail = []
for r in alt_r:
    offs = parse_md(r["md"]) if r["md"] else []
    # offsets counted within aligned match-segments; convert to ref pos 1-based
    refe_positions = []
    i = 0
    for off in offs:
        refe_positions.append(r["start"] + off)  # start is 1-based, offs 0-based within matches
    dists = sorted(abs(p - POS1) for p in refe_positions)
    alt_detail.append(dict(name=r["name"], strand=r["strand"], bq=r["bq"], start=r["start"],
                           nm=r["nm"], mm_positions=refe_positions,
                           nearest_other_mm_bp=(min(d for d in dists if d > 0), None) if any(d > 0 for d in dists) else None))

report = dict(
    n_prim=len(rows), n_ref=len(ref_r), n_alt=len(alt_r),
    ref_NM=agg([r["nm"] for r in ref_r if r["nm"] is not None]),
    alt_NM=agg([r["nm"] for r in alt_r if r["nm"] is not None]),
    ref_reads_with_2plus_mm=sum(1 for r in ref_r if (r["nm"] or 0) >= 2), ref_frac=round(sum(1 for r in ref_r if (r["nm"] or 0) >= 2) / max(1, len(ref_r)), 3),
    alt_reads_with_2plus_mm=sum(1 for r in alt_r if (r["nm"] or 0) >= 2), alt_frac=round(sum(1 for r in alt_r if (r["nm"] or 0) >= 2) / max(1, len(alt_r)), 3),
    alt_mm_position_histogram=dict(),
    alt_nearest_other_mm_hist=dict(),
)
posc = collections.Counter(p for d in alt_detail for p in d["mm_positions"])
report["alt_mm_position_histogram"] = {str(k): v for k, v in sorted(posc.items())}
nh = collections.Counter(d["nearest_other_mm_bp"][0] for d in alt_detail if d["nearest_other_mm_bp"])
report["alt_nearest_other_mm_hist"] = {str(k): v for k, v in sorted(nh.items())}
report["alt_detail"] = alt_detail
out = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0085/extra_context.json"
with open(out, "w") as fh:
    json.dump(report, fh, indent=2)
slim = {k: v for k, v in report.items() if k != "alt_detail"}
print(json.dumps(slim, indent=2))