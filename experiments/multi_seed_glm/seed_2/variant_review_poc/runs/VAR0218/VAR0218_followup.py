#!/usr/bin/env python
"""VAR0218 follow-up: per-read mismatch positions for alt vs ref reads near the site.

Questions:
 1. What is the ref-read consensus at pos-2..pos+2 (so alt-read neighbor bases can be
    compared against locus consensus, not guessed reference)?
 2. Where exactly do the alt reads' mismatches (NM) fall inside their aligned span?
    Shared identical non-alt mismatch positions across alt reads = systematic
    misalignment/paralog signature; scattered unique near-end mismatches = random error.
 3. Compare NM distribution of REF reads matched to alt reads' length class (53-73bp),
    since NM scales with read length and the alt reads are all short.
"""
import json, sys, statistics as st
from collections import Counter, defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr1", 17845756, "A", "G"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0218/evidence_followup.json"

report = {}

bam = bam_access.open_tumor()

# 1) flank consensus among ref reads
flank_counter = defaultdict(Counter)
reads = []
for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        a = pr.alignment
        if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
            continue
        qp = pr.query_position
        if qp is None or a.query_sequence is None:
            continue
        base = a.query_sequence[qp].upper()
        bq = int(a.query_qualities[qp]) if a.query_qualities is not None else 0
        refpos = a.get_reference_positions()
        span = set(refpos)
        nbs = {}
        for off in (-2, -1, 1, 2):
            p = POS0 + off
            if p in span:
                i = refpos.index(p)
                nbs[off] = a.query_sequence[i].upper()
        reads.append(dict(base=base, bq=bq, nbs=nbs, len=a.query_length, nm=None))
        for off, b in nbs.items():
            flank_counter[off][b] += 1

report["flank_consensus_among_all_primary_reads"] = {
    str(k): dict(v.most_common()) for k, v in sorted(flank_counter.items())}

# 2+3) full read fetch over the site span; collect per-read mismatch positions vs consensus pileup
# Build consensus over +/-60bp from majority, then per read record mismatch positions.
half = 60
win_lo, win_hi = POS1 - half, POS1 + half
cols = {}
for col in bam.pileup(CHROM, win_lo - 1, win_hi, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    obs = Counter()
    for pr in col.pileups:
        a = pr.alignment
        if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
            continue
        qp = pr.query_position
        if qp is None:
            continue
        obs[a.query_sequence[qp].upper()] += 1
    if obs:
        cols[col.reference_pos] = obs.most_common(1)[0][0]

def read_mismatch_positions(a):
    """positions (1-based genomic) where this read's base != local consensus, BQ>=20."""
    out = []
    refpos = a.get_reference_positions()
    qs = a.query_sequence
    qqual = a.query_qualities
    for i, p in enumerate(refpos):
        if p not in cols:
            continue
        b = qs[i].upper()
        bq = int(qqual[i]) if qqual is not None else 0
        if b != cols[p] and bq >= 20:
            out.append(dict(pos=p + 1, base=b, cons=cols[p], bq=bq,
                            dist_from_site=p - POS0,
                            dist_from_read_end=min(i, len(qs) - 1 - i)))
    return out

alt_reads, ref_short_reads = [], []
for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    seen = set()
    for pr in col.pileups:
        a = pr.alignment
        if a.query_name in seen:
            continue
        seen.add(a.query_name)
        if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
            continue
        qp = pr.query_position
        if qp is None:
            continue
        base = a.query_sequence[qp].upper()
        rec = dict(name=a.query_name, base=base, len=a.query_length,
                   strand="-" if a.is_reverse else "+", mapq=int(a.mapping_quality),
                   mism=read_mismatch_positions(a))
        try:
            rec["nm"] = int(a.get_tag("NM"))
        except KeyError:
            rec["nm"] = None
        qp2 = rec  # keep
        if base == ALT:
            alt_reads.append(rec)
        elif base == REF and a.query_length <= 73:
            ref_short_reads.append(dict(name=rec["name"], len=rec["len"], nm=rec["nm"],
                                        n_mism=len(rec["mism"]),
                                        mism=[m["pos"] for m in rec["mism"]]))
bam.close()

report["alt_read_mismatch_positions"] = [
    dict(name=r["name"], len=r["len"], strand=r["strand"], mapq=r["mapq"], nm=r["nm"],
         mism=r["mism"]) for r in alt_reads]
report["ref_reads_le73bp"] = ref_short_reads
ref_nm_short = [r["nm"] for r in ref_short_reads if r["nm"] is not None]
ref_nmism_short = [r["n_mism"] for r in ref_short_reads]
report["ref_le73bp_nm"] = dict(n=len(ref_nm_short), mean=round(float(st.mean(ref_nm_short)), 3) if ref_nm_short else None,
                               median=float(st.median(ref_nm_short)) if ref_nm_short else None,
                               max=max(ref_nm_short) if ref_nm_short else None)
report["ref_le73bp_n_mism"] = dict(n=len(ref_nmism_short), mean=round(float(st.mean(ref_nmism_short)), 3) if ref_nmism_short else None,
                                   max=max(ref_nmism_short) if ref_nmism_short else None,
                                   n_zero=sum(1 for x in ref_nmism_short if x == 0))

with open(OUT, "w") as fh:
    json.dump(report, fh, indent=2)

print("flank consensus (primary reads, pos-2..+2):", json.dumps(report["flank_consensus_among_all_primary_reads"]))
print("alt reads, non-consensus mismatches (BQ>=20):")
for r in report["alt_read_mismatch_positions"]:
    print("  ", r["name"][:20], "len", r["len"], r["strand"], "mapq", r["mapq"], "nm", r["nm"])
    for m in r["mism"]:
        print("       pos", m["pos"], m["base"], "->", m["cons"], "bq", m["bq"],
              "distFromSite", m["dist_from_site"], "distFromReadEnd", m["dist_from_read_end"])
    if not r["mism"]:
        print("       (no BQ>=20 mismatches vs consensus besides possibly the site)")
print("ref reads <=73bp: n=%s NM=%s n_mismVsConsensus=%s" % (
    report["ref_le73bp_nm"], report["ref_le73bp_nm"], report["ref_le73bp_n_mism"]))