#!/usr/bin/env python
"""VAR0228 supplemental 8: extend the sample-vs-reference divergent-site scan to
the mates' spans of the alt reads; check whether alt reads' MATES carry the
reference (paralog) allele at homozygous divergent sites. Only the two alignment
files via bam_access. No verdict emitted.
"""
import json, re, sys
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

VAR0 = 17037973 - 1
REG_LO, REG_HI = VAR0 - 3000, VAR0 + 3000


def md_subs(aln):
    out = []
    if not aln.has_tag("MD"):
        return out
    pos = aln.reference_start
    for tok in re.finditer(r"(\d+)|([ACGTN])|(\^[A-Z]+)", aln.get_tag("MD")):
        t = tok.group(0)
        if t.isdigit():
            pos += int(t)
        elif t.startswith("^"):
            pos += len(t) - 1
        else:
            out.append((pos, t))
            pos += 1
    return out


alt_names = {
    "tumor": ["K00139:315:HKKFGBBXX:3:1128:8785:15662",
              "K00139:315:HKKFGBBXX:3:2120:12053:3180",
              "K00139:315:HKKFGBBXX:3:2121:12215:21639"],
    "normal": ["K00139:316:HKKGKBBXX:3:1205:24497:8102"],
}
out = {}
for tag, names in alt_names.items():
    bam = bam_access.open_tumor() if tag == "tumor" else bam_access.open_normal()
    # 1) fetch the alt reads + their mates
    targets = {}
    for aln in bam.fetch("chr22", REG_LO, REG_HI):
        if aln.query_name in names:
            targets.setdefault(aln.query_name, []).append(aln)
    reads = {}
    for nm, lst in targets.items():
        recs = {("mate" if r.is_read2 else ("read1" if r.is_read1 else "sec")): r
                for r in lst}
        for k, r in recs.items():
            reads.setdefault(nm, {})[k] = r
    # 2) divergent sites over the extended window from MQ>=40 reads not carrying alt
    sub_votes = {}
    for aln in bam.fetch("chr22", REG_LO, REG_HI):
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
            continue
        if aln.mapping_quality < 40:
            continue
        if VAR0 in [p for p, _ in md_subs(aln)]:
            continue
        for p, rb in md_subs(aln):
            sub_votes.setdefault((p, rb), set()).add((aln.query_name, aln.is_read1))
    divergent = sorted((p, rb) for (p, rb), s in sub_votes.items() if len(s) >= 5)
    # 3) for each alt read and its mate: check their alleles at divergent sites
    res = {}
    for nm, recs in reads.items():
        for kind, aln in recs.items():
            if aln is None:
                continue
            amap = {}
            if aln.query_sequence:
                for q, r in aln.get_aligned_pairs():
                    if q is not None and r is not None:
                        amap[r] = aln.query_sequence[q].upper()
            checks = []
            for p, rb in divergent:
                if p in amap:
                    checks.append(dict(site1=p + 1, site_ref=rb, read_base=amap[p],
                                       carries=("ref" if amap[p] == rb else "sample")))
            res.setdefault(nm, {})[kind] = dict(
                start1=aln.reference_start + 1, end1=aln.reference_end, rev=aln.is_reverse,
                mapq=aln.mapping_quality,
                md=aln.get_tag("MD") if aln.has_tag("MD") else None,
                nm=aln.get_tag("NM") if aln.has_tag("NM") else None,
                divergent_checks=checks,
                n_ref_allele=sum(1 for c in checks if c["carries"] == "ref"),
                n_sample_allele=sum(1 for c in checks if c["carries"] == "sample"))
    bam.close()
    out[tag] = dict(divergent_sites=[[p + 1, rb] for p, rb in divergent], alt_read_checks=res)

with open("supp_mates.json", "w") as fh:
    json.dump(out, fh, indent=2, default=str)
print(json.dumps(out, indent=2, default=str))