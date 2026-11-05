"""Check allele distribution at neighboring site chr10:131853106 (ref G) seen as a
second mismatch on 2 of 4 alt reads at the VAR0173 locus."""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

def counts(bam, pos):
    pos0 = pos - 1
    c = collections.Counter()
    strands = collections.Counter()
    for read in bam.fetch("chr10", pos0, pos0 + 1):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        rpos = read.get_reference_positions()
        if pos0 not in rpos:
            continue
        b = read.seq[rpos.index(pos0)]
        c[b] += 1
        strands[("-" if read.is_reverse else "+") + b] += 1
    return dict(c), dict(strands)

out = {}
with open_tumor() as tb:
    out["tumor_131853141"] = counts(tb, 131853141)
    out["tumor_131853106"] = counts(tb, 131853106)
with open_normal() as nb:
    out["normal_131853106"] = counts(nb, 131853106)
print(json.dumps(out, indent=2))