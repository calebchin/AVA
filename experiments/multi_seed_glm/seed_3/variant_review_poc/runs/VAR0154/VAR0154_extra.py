#!/usr/bin/env python
"""VAR0154 extra probes v2. Differences from v1: with_seq already complements for
reverse reads, so no extra complement (that bug made reverse ref reads look like
100% mismatches). Adds: ref-read length/NM structure, alt-read mismatch positions,
the 'other' base at the site, offset of candidate from both read ends.
"""
import json, sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr7", 53260314, "C", "T"
POS0 = POS1 - 1


def profile(bam):
    reads = [r for r in bam.fetch(CHROM, POS0 - 60, POS0 + 60)
             if not (r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail)]
    at_site = []
    for r in reads:
        if not (r.reference_start <= POS0 < (r.reference_end or 0)):
            continue
        pairs = r.get_aligned_pairs(with_seq=True)
        b = q = None
        for qpos, rpos, s in pairs:
            if rpos == POS0:
                if qpos is not None:
                    b = r.query_sequence[qpos].upper()
                    q = int(r.query_qualities[qpos]) if r.query_qualities else None
                break
        # noncandidate mismatches: with_seq base is already orientation-corrected
        mm_pos0, mm_from_cand = [], []
        for qpos, rpos, s in pairs:
            if qpos is None or rpos is None or not isinstance(s, str) or abs(rpos - POS0) > 100:
                continue
            if r.query_sequence[qpos].upper() != s.upper():
                mm_pos0.append(qpos)
                mm_from_cand.append(qpos - 0 if False else 0)
        mism = mm_pos0
        # offsets of candidate from read ends
        qlen = r.query_length
        # candidate qpos
        cq = None
        for qpos, rpos, s in pairs:
            if rpos == POS0:
                cq = qpos
                break
        offsets = (cq, qlen - 1 - cq) if (cq is not None) else (None, None)
        # remove candidate itself from mismatch list for alt reads
        if cq is not None and cq in mism:
            mism = [m for m in mism if m != cq]
        at_site.append(dict(base=b, bq=q, mapq=r.mapping_quality, rev=r.is_reverse,
                            qlen=qlen, nm=(int(r.get_tag("NM")) if r.has_tag("NM") else -1),
                            start=r.reference_start - 1, mate=r.next_reference_start - 1,
                            qname=r.query_name, off_start=offsets[0], off_end=offsets[1],
                            noncand_mm=len(mism),
                            mm_rel_to_cand=sorted(m - cq for m in mism) if cq is not None else [],
                            mm_rel_to_ends=sorted([m, qlen - 1 - m] for m in mism)[:0] or
                                          sorted(min(m, qlen - 1 - m) for m in mism)))
    alt = [r for r in at_site if r["base"] == ALT]
    ref = [r for r in at_site if r["base"] == REF]
    oth = [r for r in at_site if r["base"] not in (REF, ALT)]
    ref_nm = [r["nm"] for r in ref]
    ref_len = sorted(r["qlen"] for r in ref)
    short_ref = [r for r in ref if r["qlen"] <= 70]
    return dict(depth=len(at_site), alt_n=len(alt), ref_n=len(ref),
                other=([dict(base=r["base"], bq=r["bq"], mapq=r["mapq"], nm=r["nm"], rev=r["rev"]) for r in oth] if oth else None),
                ref_nm=dict(med=(st.median(ref_nm) if ref_nm else None),
                            mean=round(st.mean(ref_nm), 2) if ref_nm else None,
                            ge3=sum(1 for v in ref_nm if v >= 3), n=len(ref_nm)),
                ref_len=dict(min=ref_len[0] if ref_len else None,
                             max=ref_len[-1] if ref_len else None,
                             n_le70=len(short_ref), pct_le70=round(len(short_ref) / max(len(ref), 1), 3)),
                short_ref_nm=dict(vals=[r["nm"] for r in short_ref]),
                alt_mm=dict(vals=[(r["qname"], r["qlen"], r["noncand_mm"], r["nm"], r["mm_rel_to_cand"]) for r in alt]),
                alt_offsets=[(r["qname"], r["qlen"], r["off_start"], r["off_end"], r["bq"], r["nm"]) for r in alt],
                alt_mm_near_ends=dict(vals=[(r["qname"], r["mm_rel_to_ends"]) for r in alt]))

out = {}
for name, opener in dict(tumor=bam_access.open_tumor, normal=bam_access.open_normal).items():
    bam = opener()
    out[name] = profile(bam)
    bam.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0154/extra_features.json", "w") as fh:
    json.dump(out, fh, indent=2, default=str)
print(json.dumps(out, indent=2, default=str))