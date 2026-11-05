#!/usr/bin/env python
"""Third check for VAR0223: localize secondary mismatches in alt vs ref reads.

MD tag is absent from these alignments, so mismatches are found by comparing each
read's base at every reference position in +/-50bp to the pileup consensus base
(majority of BQ>=30 reads) at that position. Reports per-read secondary mismatch
counts and whether mismatches recur at shared sites (recurrent-artifact signature).
Appends results to evidence.json under "supplemental.local_mismatch_sites".
"""
import json, os, sys
from collections import defaultdict

WORK = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
sys.path.insert(0, WORK)
import bam_access

CHROM, POS1, REF, ALT = "chr6", 119669708, "C", "T"
POS0 = POS1 - 1
WIN = 50

bam = bam_access.open_tumor()
# classify reads at the candidate position
cand_base = {}
for aln in bam.fetch(CHROM, POS0, POS0 + 1):
    if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
        continue
    if aln.query_sequence is None:
        continue
    if not (aln.reference_start <= POS0 < (aln.reference_end or 0)):
        continue
    b = None
    for qp, rp in aln.get_aligned_pairs():  # pysam order: (query_pos, ref_pos)
        if rp == POS0 and qp is not None:
            b = aln.query_sequence[qp].upper(); break
        if rp is not None and rp > POS0:
            break
    if b:
        cand_base[aln.query_name] = b

mismatch_per_read = defaultdict(int)
site_reads = defaultdict(list)  # pos -> [names]
for p in range(POS0 - WIN, POS0 + WIN + 1):
    if p == POS0:
        continue
    counts = defaultdict(list)  # base -> base qualities
    per_read = {}
    for c in bam.pileup(CHROM, p, p + 1, truncate=True, stepper="nofilter",
                        max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if c.reference_pos != p:
            continue
        for pr in c.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[pr.query_position].upper()
            bq = int(aln.query_qualities[pr.query_position]) if aln.query_qualities else 0
            counts[base].append(bq)
            per_read[aln.query_name] = (base, bq)
        break  # only this column
    if not counts:
        continue
    hi = {b: [q for q in qs if q >= 30] for b, qs in counts.items()}
    consensus, best_n = None, 0
    for b, qs in hi.items():
        if len(qs) > best_n:
            consensus, best_n = b, len(qs)
    if consensus is None or best_n < 10:
        continue  # not enough support to score mismatches
    for name, (base, bq) in per_read.items():
        if base != consensus and name in cand_base and bq >= 20:
            mismatch_per_read[name] += 1
            site_reads[p].append(name)
bam.close()

alt_reads = {n for n, b in cand_base.items() if b == ALT}
ref_reads = {n for n, b in cand_base.items() if b == REF}


def stats(names):
    vals = [mismatch_per_read[n] for n in names if n in mismatch_per_read]
    n0 = sum(1 for v in vals if v == 0); n1 = sum(1 for v in vals if v == 1)
    n2plus = sum(1 for v in vals if v >= 2)
    return dict(n=len(vals), m0=n0, m1=n1, m_ge2=n2plus,
                mean=round(sum(vals) / len(vals), 3) if vals else None)


res = dict(window_bp=WIN, alt_local_secondary_mism=stats(sorted(alt_reads)),
           ref_local_secondary_mism=stats(sorted(ref_reads)),
           multi_read_sites={str(p): len(names) for p, names in sorted(site_reads.items())
                             if len({n for n in names if n in alt_reads}) >= 2},
           )
res["n_multi_read_sites"] = len(res["multi_read_sites"])
res["note"] = ("secondary mismatches vs pileup consensus (BQ>=30 majority), BQ>=20 read bases, "
               "candidate position excluded; 'multi_read_sites' = consensus-mismatch sites hit "
               "by >=2 ALT reads (recurrent-artifact signature)")

ev_path = os.path.join(WORK, "evidence.json")
with open(ev_path) as fh:
    ev = json.load(fh)
ev.setdefault("supplemental", {})["local_mismatch_sites"] = res
with open(ev_path, "w") as fh:
    json.dump(ev, fh, indent=2)
with open(os.path.join(WORK, "VAR0223_local_mism.json"), "w") as fh:
    json.dump(res, fh, indent=2)

print(json.dumps(res, indent=2))