#!/usr/bin/env python
"""VAR0297 supplemental checks: fragment orientation (F1R2/F2R1) of ref vs alt
reads (FFPE C>T / OXOG G>T act in a strand- and orientation-specific way),
mate-overlap concordance, and a tumor-vs-normal Fisher exact for germline signal."""
import json, sys, collections
import pysam
from scipy.stats import fisher_exact

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS0, REF, ALT = "chr7", 94743745, "G", "A"

def grab(bam):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln, qpos = pr.alignment, pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            out.append(dict(base=base, bq=bq, rev=aln.is_reverse, read1=aln.is_read1,
                            read2=aln.is_read2, name=aln.query_name,
                            start=int(aln.reference_start), mate=int(aln.next_reference_start)
                            if aln.next_reference_start >= 0 else None))
    return out

rep = {}
for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    reads = grab(bam)
    bam.close()
    alt = [r for r in reads if r["base"] == ALT]
    ref = [r for r in reads if r["base"] == REF]
    orient = lambda rs: collections.Counter(
        ("F1R2" if r["read1"] and not r["rev"] else
         "F1R2" if False else
         "F2R1" if r["read2"] and not r["rev"] else
         "F2R1" if False else "?") for r in rs)
    # correct orientation labeling: read1 forward or read2 reverse => F1R2 (FR pair);
    # read1 reverse or read2 forward => F2R1 (RF pair)
    def ori(r):
        if r["read1"]:
            return "R1_fwd" if not r["rev"] else "R1_rev"
        return "R2_fwd" if not r["rev"] else "R2_rev"
    ori_alt = collections.Counter(ori(r) for r in alt)
    ori_ref = collections.Counter(ori(r) for r in ref)
    strand_alt = collections.Counter("fwd" if not r["rev"] else "rev" for r in alt)
    # mate overlap: fragments with both mates observed at site
    qnames = collections.Counter(r["name"] for r in alt)
    both = {n: [r for r in alt if r["name"] == n] for n, c in qnames.items() if c >= 2}
    discordant = []
    for n, rr in both.items():
        if len({(x["base"], x["bq"]) for x in rr}) > 1:
            discordant.append(n)
    rep[tag] = dict(depth=len(reads), alt=len(alt), ref=len(ref),
                    alt_orientation=dict(ori_alt), ref_orientation=dict(ori_ref),
                    alt_strand=dict(strand_alt),
                    fragments_covering_site_by_both_mates=len(both),
                    mate_discordant_fragments=discordant)

# germline vs somatic: tumor 21/121 vs normal 0/66
tt = [[rep["tumor"]["alt"], rep["tumor"]["ref"]], [rep["normal"]["alt"], rep["normal"]["ref"]]]
_, p = fisher_exact(tt)
rep["fisher_tumor_vs_normal_p"] = float(p)
# binomial P(0 alt in normal | germline het p ~ tumor vaf)
from math import comb
vaf = rep["tumor"]["alt"] / (rep["tumor"]["alt"] + rep["tumor"]["ref"])
rep["p_normal_0alt_if_vaf_tumor"] = (1 - vaf) ** rep["normal"]["depth"]

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0297/evidence_supp.json", "w") as fh:
    json.dump(rep, fh, indent=2)
print(json.dumps(rep, indent=2))