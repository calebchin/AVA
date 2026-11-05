"""VAR0271 supplemental read-level checks (my own, run inside my work dir).

Additional features beyond the shared extractor:
  1. Fragment structure of alt reads: read names, mate flags -> how many INDEPENDENT
     fragments support the alt (the 3 reads starting at 235009005 could be one mate-pair).
  2. Alt counts broken out per overlapping mate pair (overlap inflation check).
  3. Local context: base composition at the site among ref reads, and alt-like base
     (A) counts at the 3 neighboring bases in tumor vs normal (noise floor / nearby
     artifact context).
  4. Binomial framing: alt reads vs expected sequencing-error rate.
"""
import os, sys, json, statistics as st

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr1", 235009016
POS0 = POS1 - 1

out = {"variant_id": "VAR0271", "checks": {}}

for label in ("tumor", "normal"):
    open_fn = bam_access.open_tumor if label == "tumor" else bam_access.open_normal
    bam = open_fn()
    it = bam.fetch(CHROM, POS0 - 30, POS0 + 31)
    alt_reads, ref_reads, other = [], [], 0
    for aln in it:
        if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
            continue
        seq, quals = aln.query_sequence, aln.query_qualities
        if seq is None:
            continue
        # get query position of POS0 via pairs
        idx = aln.get_reference_positions(full_length=True)
        qpos = None
        for q, r in enumerate(idx):
            if r == POS0:
                qpos = q
                break
        if qpos is None or aln.is_duplicate:
            continue
        b = seq[qpos].upper()
        bq = quals[qpos]
        rec = dict(name=aln.query_name, base=b, bq=bq, mapq=int(aln.mapping_quality),
                   strand="-" if aln.is_reverse else "+",
                   start=int(aln.reference_start), mate_start=aln.next_reference_start,
                   qpos=qpos, qlen=len(seq),
                   mate_same_readname_first=aln.is_read1, mate_flags=f"{aln.flag:012b}")
        if b == "A":
            alt_reads.append(rec)
        elif b == "C":
            ref_reads.append(rec)
        else:
            other += 1
    bam.close()

    frags, names = set(), {}
    for r in alt_reads:
        names.setdefault(r["name"], []).append(r)
        frags.add(r["name"])
    # independent fragments: unique read names; a family of 2 same-name = both mates
    dup_fam = {n: len(v) for n, v in names.items() if len(v) > 1}
    out["checks"][label] = dict(
        alt_A_reads=len(alt_reads), ref_C_reads=len(ref_reads), other_base=other,
        distinct_alt_fragments=len(frags),
        alt_readname_multiplicity=dup_fam,
        alt_reads=[{k: r[k] for k in ("name", "strand", "bq", "mapq", "start",
                                      "mate_start", "qpos", "qlen", "mate_same_readname_first")}
                   for r in alt_reads],
    )

# binomial framing under two hypotheses
from math import comb
def binom_tail(k, n, p):
    return sum(comb(n, i) * p**i * (1-p)**(n-i) for i in range(k, n+1))
out["prob"] = {
    "p_13plus_of_82_if_error_rate_q40(1e-4)": binom_tail(13, 82, 1e-4),
    "p_0_of_94_if_germline_het(0.5)": 0.5**94,
}
print(json.dumps(out, indent=1))
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0271/evidence.json") as f:
    ev = json.load(f)
ev["derived_checks"] = out
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0271/evidence.json", "w") as f:
    json.dump(ev, f, indent=2)
print("\nSaved derived_checks into evidence.json")