"""Second custom pass for VAR0237: no reference fasta needed.
  A. Alt read CIGARs + mate flags (mate position/mate on same locus? overlap?).
  B. Window scan POS-60..POS+60: per-position counts of non-majority bases and
     indel-carrying reads -> nearby variant/indel that could cause misalignment.
"""
import sys, json, statistics as st
from collections import Counter, defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import pysam
import bam_access

CHROM, POS, REF, ALT = "chr20", 29359345, "G", "T"
POS0 = POS - 1
W = 60

def cigar_str(a):
    return "".join(f"{l}{op}" for op, l in (a.cigartuples or []))

out = {}
for bam, label in ((bam_access.open_tumor(), "tumor"), (bam_access.open_normal(), "normal")):
    # --- reads overlapping the site ---
    site_reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            site_reads.append(aln)
    # alt-read detail incl mates
    alt_rows = []
    for aln in site_reads:
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
            continue
        qpos = aln.get_aligned_pairs(matches_only=True)
        base = None
        for qp, rp in qpos:
            if rp == POS0:
                base = aln.query_sequence[qp].upper()
                break
        if base != ALT:
            continue
        mpos = aln.next_reference_start
        mate_near = (mpos == aln.reference_start) or (abs((mpos or -1) - POS0) <= 150)
        alt_rows.append(dict(
            name=aln.query_name, cigar=cigar_str(aln), mapq=aln.mapping_quality,
            rev=aln.is_reverse, refstart=aln.reference_start, refend=aln.reference_end,
            mate_start=mpos, mate_rev=aln.mate_is_reverse, proper=aln.is_proper_pair,
            len=aln.query_length, nm=aln.get_tag("NM") if aln.has_tag("NM") else None,
            ins=sum(l for op, l in aln.cigartuples if op == 1),
            dele=sum(l for op, l in aln.cigartuples if op == 2)))
    # group alt reads by name to find mate pairs both at site
    names = Counter(r["name"] for r in alt_rows)

    # --- window per-position nonref counts ---
    win = {}
    for p in range(POS0 - W, POS0 + W + 1):
        rec = defaultdict(int)
        for col in bam.pileup(CHROM, p, p + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != p:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                    continue
                if pr.query_position is None or aln.query_sequence is None:
                    rec["NA"] += 1
                    continue
                rec[aln.query_sequence[pr.query_position].upper()] += 1
        tot = sum(v for k, v in rec.items() if k != "NA")
        if tot == 0:
            win[p + 1] = None
            continue
        top, topn = max(((k, v) for k, v in rec.items() if k != "NA"), key=lambda kv: kv[1])
        others = {k: v for k, v in rec.items() if k not in (top, "NA") and v > 0}
        win[p + 1] = dict(ref=(p + 1), depth=tot, top=top, topn=topn,
                          nonref=others, na=rec.get("NA", 0))
    # reads overlapping site that carry an indel
    indel_reads = []
    for aln in site_reads:
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
            continue
        ct = aln.cigartuples or []
        if any(op in (1, 2) for op, _ in ct):
            indel_reads.append(dict(name=aln.query_name, cigar=cigar_str(aln),
                                    mapq=aln.mapping_quality, rev=aln.is_reverse,
                                    start=aln.reference_start, base=None))
    out[label] = dict(alt_rows=alt_rows, alt_name_counts=dict(names), window=win,
                      indel_reads=indel_reads, site_n=len(alt_rows))
    bam.close()

out_path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0237/custom_checks2.json"
with open(out_path, "w") as fh:
    json.dump(out, fh, indent=2, default=str)

print("== ALT READS ==")
print(json.dumps(out["tumor"]["alt_rows"], indent=1, default=str))
print("alt name dup counts:", out["tumor"]["alt_name_counts"])
print("indel reads at site:", json.dumps(out["tumor"]["indel_reads"], default=str))
print("== WINDOW nonref (tumor) ==")
for p, rec in out["tumor"]["window"].items():
    if rec and rec["nonref"]:
        print(rec)
print("== WINDOW nonref (normal) ==")
for p, rec in out["normal"]["window"].items():
    if rec and rec["nonref"]:
        print(rec)