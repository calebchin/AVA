#!/usr/bin/env python
"""Custom context view for VAR0251 (my working-dir helper, not the shared script).
Adds: ref-read end-dist baseline, read lengths, mate support of alt fragments,
misalignment/indel context near the alt site on alt reads, and local ref context."""
import json, os, sys
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr9", 61533648, "T", "G"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0251/context.json"

def collect(bam):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = bq = end_dist = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
                qlen = aln.query_length or len(aln.query_sequence)
                end_dist = min(qpos, qlen - 1 - qpos)
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            rows.append(dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                             rev=aln.is_reverse, end_dist=end_dist, nm=nm,
                             qpos=qpos, qlen=aln.query_length,
                             rstart=int(aln.reference_start), rend=int(aln.reference_end),
                             qname=aln.query_name, mate_start=aln.next_reference_start,
                             dup=aln.is_duplicate, sec=aln.is_secondary, supp=aln.is_supplementary,
                             cig=aln.cigartuples))
    return rows

t = collect(bam_access.open_tumor())
n = collect(bam_access.open_normal())

def prim(rows):
    return [r for r in rows if not (r["sec"] or r["supp"] or r["dup"]) and not r["cig"] is None and r["base"] is not None]

tp, np_ = prim(t), prim(n)
tref = [r for r in tp if r["base"] == REF]
talt = [r for r in tp if r["base"] == ALT]

# ref end-dist baseline (same length reads expected)
ref_ed = sorted(r["end_dist"] for r in tref)
alt_ed = sorted(r["end_dist"] for r in talt)
qlens = sorted({r["qlen"] for r in tp})

# mate check: does the mate of each alt fragment also cover the site, and with which base?
mates = {}
for r in tp:
    mates.setdefault(r["qname"], []).append(r)

alt_detail = []
for a in talt:
    frags = mates.get(a["qname"], [])
    alt_detail.append(dict(qname=a["qname"], mapq=a["mapq"], bq=a["bq"], rev=a["rev"],
                           end_dist=a["end_dist"], qpos=a["qpos"], qlen=a["qlen"],
                           span=(a["rstart"], a["rend"]), nm=a["nm"],
                           n_reads_same_qname=len(frags),
                           other_reads_bases=[(x["base"], x["mapq"], x["rev"]) for x in frags if x is not a]))

# indel / CIGAR context on alt reads: any indel within +-10bp of the site?
indel_near = []
for a in talt:
    # walk cigar to find ops overlapping POS0+-10
    pos = a["rstart"]; near = []
    for op, l in a["cig"]:
        if op in (0, 7, 8): pos += l
        elif op == 1: near.append(("I", l, pos)); pos += l
        elif op in (2, 3): near.append(("D" if op == 2 else "N", l, pos)); pos += l
        elif op == 4: pos += l  # soft clip already counted by rstart? (rstart excludes clip)
    indel_near.append(dict(qname=a["qname"], near_ops=near))

# ref context sequence around site from an alt read (to check homopolymer/repeat)
ctx = None
if talt:
    aln = None
    for col in bam_access.open_tumor().pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter"):
        if col.reference_pos == POS0:
            for pr in col.pileups:
                if pr.alignment.query_name == talt[0]["qname"] and pr.query_position is not None:
                    seq = pr.alignment.query_sequence
                    qp = pr.query_position
                    qs = pr.alignment.reference_start
                    off = POS0 - qs  # approx offset in query if no indels upstream
                    lo, hi = max(0, qp - 15), min(len(seq), qp + 16)
                    ctx = dict(seq_around=seq[lo:hi], qp_in_window=qp - lo, ref_start=qs)
            break

# normal: how many reads total, ref base qualities, any alt among secondary/supplementary?
nsec = [r for r in n if r["sec"] or r["supp"]]

out = dict(
    tumor=dict(n_reads=len(tp), ref_end_dist=ref_ed, alt_end_dist=alt_ed,
               read_qlens=qlens, ref_mapqs=sorted(r["mapq"] for r in tref),
               alt_detail=alt_detail, alt_indel_near=indel_near, ctx=ctx),
    normal=dict(n_reads=len(np_), bases={b: sum(1 for r in np_ if r["base"] == b) for b in "ACGTN"},
                sec_supp=len(nsec)),
)
with open(OUT, "w") as fh:
    json.dump(out, fh, indent=2)
print(json.dumps(out, indent=2)[:6000])