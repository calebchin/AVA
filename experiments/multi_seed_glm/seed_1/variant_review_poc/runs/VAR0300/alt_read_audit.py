#!/usr/bin/env python
"""Follow-up audit for the 3 alt reads at chr11:70349167 T>A.

Question: are the 3 alt-bearing reads generally error-prone (many mismatches and
low-Q bases elsewhere in the same read), or clean reads whose only deviation is
the T>A? For each alt read we scan its whole aligned span with the MD tag to
count mismatches, and count BQ<20 bases. As control we do the same for a sample
of ref reads in the same window.
"""
import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

SITE0 = 70349167 - 1
ALT_QNAMES = set()
TUMOR_ALT = [
    "K00139:315:HKKFGBBXX:7:1227:6308:18510",
    "K00139:315:HKKFGBBXX:3:2217:15169:20637",
    "K00139:315:HKKFGBBXX:1:2225:7841:35299",
]


def md_mismatches(aln):
    """Count mismatches from the MD tag (works even without a reference fasta)."""
    try:
        md = aln.get_tag("MD")
    except KeyError:
        return None
    import re
    # total aligned ref length = sum of M/D/N/= /X blocks handled via MD numbers
    # count mismatch letters in MD
    mism = len(re.findall(r"[ACGTacgt]", md))
    # also count I (insertions) which aren't in MD
    ins = sum(l for op, l in (aln.cigartuples or []) if op == 1)
    return mism, ins, str(md)


def audit(bam, tag):
    out = []
    for aln in bam.fetch("chr11", SITE0, SITE0 + 1):
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
            continue
        if not (aln.reference_start <= SITE0 < (aln.reference_end or 0)):
            continue
        if aln.query_name not in TUMOR_ALT:
            continue
        quals = aln.query_qualities
        lowq = sum(1 for q in quals if q < 20) if quals else None
        mdinfo = md_mismatches(aln)
        out.append(dict(qname=aln.query_name, tag=tag, cigar=aln.cigarstring,
                        lowq_bases=lowq, qlen=aln.query_length, md=mdinfo))
    return out

# control: sample of ref reads at the site with BQ>=20
def control(bam, tag, n=20):
    out = []
    import re
    site_chars = {}
    for aln in bam.fetch("chr11", SITE0, SITE0 + 1):
        if len(out) >= n:
            break
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
            continue
        if not (aln.reference_start <= SITE0 < (aln.reference_end or 0)):
            continue
        try:
            md = aln.get_tag("MD")
        except KeyError:
            md = None
        mism = len(re.findall(r"[ACGTacgt]", md)) if md else None
        ins = sum(l for op, l in (aln.cigartuples or []) if op == 1)
        quals = aln.query_qualities
        lowq = sum(1 for q in quals if q < 20) if quals else None
        out.append(dict(qname=aln.query_name, tag=tag, cigar=aln.cigarstring,
                        lowq_bases=lowq, mism_from_md=mism, ins=ins))
    return out


bt = bam_access.open_tumor()
r1 = audit(bt, "tumor") + control(bt, "tumor-ctrl", 15)
bt.close()
bn = bam_access.open_normal()
r2 = control(bn, "normal-ctrl", 15)
bn.close()
print(json.dumps(r1 + r2, indent=1))