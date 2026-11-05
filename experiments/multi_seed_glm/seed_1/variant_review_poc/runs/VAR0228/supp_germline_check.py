#!/usr/bin/env python
"""VAR0228 supplemental 7: (a) confirm 17037897 germline (sample-vs-reference)
state in the NORMAL; (b) for each alt read, find sample-vs-REFERENCE divergent
positions within the read's aligned span (from high-MQ reads' MD tags) and check
which allele the alt read carries there; (c) mate/insert info.
Uses only the two alignment files via bam_access. No verdict emitted.
"""
import json, re, sys
import pysam

sys.path.insert(0, "/Users/calebchin/Projectss".replace("ss", "s"))  # no-op guard
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

VAR0 = 17037973 - 1
REG_LO, REG_HI = 17037973 - 1200, 17037973 + 800


def md_subs(aln):
    """list of (ref0, ref_base) substitution sites from MD tag."""
    out = []
    if not aln.has_tag("MD"):
        return out
    pos = aln.reference_start
    md = aln.get_tag("MD")
    for tok in re.finditer(r"(\d+)|([ACGTN])|(\^[A-Z]+)", md):
        t = tok.group(0)
        if t.isdigit():
            pos += int(t)
        elif t.startswith("^"):
            pos += len(t) - 1
        else:
            out.append((pos, t))
            pos += 1
    return out


out = {"ref_divergent_sites": {}}
bam = bam_access.open_tumor()
# (a) pileup at 17037897 in NORMAL too (done separately below)
bam.close()

for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    # sample-vs-reference divergent sites: from reads with mapq>=40, count reads
    # whose MD registers a sub at the site with the SAME ref base
    sub_votes = {}
    read_spans = []
    for aln in bam.fetch("chr22", REG_LO, REG_HI):
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
            continue
        if aln.mapping_quality < 40:
            continue
        if VAR0 in [p for p, _ in md_subs(aln)]:
            continue  # ignore reads carrying the candidate allele
        for p, rb in md_subs(aln):
            sub_votes.setdefault(p, {}).setdefault(rb, []).append(aln.query_name)
    divergent = []
    for p, votes in sorted(sub_votes.items()):
        for rb, names in votes.items():
            uq = set(names)
            if len(uq) >= 5:
                divergent.append(dict(ref0=p, ref1=p + 1, ref_base=rb,
                                      n_reads_nonref=len(uq)))
    # keep only sites with >=5 reads (likely sample germline vs reference)
    bam.close()
    out["ref_divergent_sites"][tag] = divergent

    # check each alt read at those sites
    bam = opener()
    alt_rec = []
    for col in bam.pileup("chr22", VAR0, VAR0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != VAR0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            q = pr.query_position
            if q is None or aln.query_sequence is None:
                continue
            if aln.query_sequence[q].upper() != "C":
                continue
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            alts = aln
            rec = dict(qname=alts.query_name, mapq=alts.mapping_quality, rev=alts.is_reverse,
                       start0=alts.reference_start, end0=alts.reference_end,
                       MD=alts.get_tag("MD") if alts.has_tag("MD") else None,
                       mate_start0=alts.next_reference_start,
                       tlen=alts.template_length)
            # read bases at divergent sites within span
            checks = []
            span_set = {}
            try:
                pairs = alts.get_aligned_pairs()
            except Exception:
                pairs = []
            amap = {}
            seq = alts.query_sequence
            for q2, r2 in pairs:
                if q2 is not None and r2 is not None and seq:
                    amap[r2] = seq[q2].upper()
            for dv in divergent:
                if dv["ref0"] in amap:
                    checks.append(dict(site1=dv["ref1"], site_ref=dv["ref_base"],
                                       read_base=amap[dv["ref0"]],
                                       sample_allele="nonref" if amap[dv["ref0"]] != dv["ref_base"] else "ref"))
            rec["divergent_site_checks"] = checks
            rec["n_checks"] = len(checks)
            rec["n_sample_allele"] = sum(1 for c in checks if c["sample_allele"] == "nonref")
            alt_rec.append(rec)
    bam.close()
    out.setdefault("alt_reads_site_checks", {})[tag] = alt_rec

    # (a) 17037897 pileup in this sample, by allele, with mapq
    bam = opener()
    coldata = {"C": [], "T": [], "other": []}
    for col in bam.pileup("chr22", 17037896, 17037897, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != 17037896:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            q = pr.query_position
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            if q is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[q].upper()
            k = b if b in ("C", "T") else "other"
            coldata[k].append(dict(mapq=aln.mapping_quality, rev=aln.is_reverse))
    bam.close()
    out.setdefault("hotspot_17037897", {})[tag] = {
        k: dict(n=len(v), mq_ge40=sum(1 for x in v if x["mapq"] >= 40),
                mq_ge30=sum(1 for x in v if x["mapq"] >= 30),
                fwd=sum(1 for x in v if not x["rev"]))
        for k, v in coldata.items()}

with open("supp_germline_check.json", "w") as fh:
    json.dump(out, fh, indent=2, default=str)
print(json.dumps(out, indent=2, default=str))