#!/usr/bin/env python
"""Window mismatch check: for every tumor read at/outside the site, list mismatches
within +/-15bp; identify reads with nearby mismatch clusters; count orientation combos."""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, P0 = "chr4", 114651203
BF = bam_access.open_tumor()

def mismaps(a):
    refseq = a.get_reference_sequence()
    qseq = a.query_sequence
    out = []
    if refseq is None or qseq is None:
        return out
    for pa in a.get_aligned_pairs(matches_only=True):
        r, q = pa
        if r is None or q is None:
            continue
        if 0 <= q < len(qseq) and 0 <= r - a.reference_start < len(refseq):
            if qseq[q].upper() != refseq[r - a.reference_start].upper():
                out.append((r, q))
    return out

alt_names = {"K00139:315:HKKFGBBXX:5:2215:29034:24364",
             "K00139:315:HKKFGBBXX:7:1222:1284:49117",
             "K00139:315:HKKFGBBXX:7:2219:26791:39606",
             "K00139:315:HKKFGBBXX:3:1113:12317:47377"}

combos = collections.Counter()
rows = []
seen = set()
for col in BF.pileup(CHROM, P0, P0 + 1, truncate=True, stepper="nofilter",
                     max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != P0:
        continue
    for pr in col.pileups:
        a = pr.alignment
        nm = int(a.get_tag("NM")) if a.has_tag("NM") else None
        combos[(a.is_read1, a.is_read2, a.is_reverse)] += 1
        if a.query_name in seen:
            continue
        seen.add(a.query_name)
        ms = mismaps(a)
        near = [r - P0 for r, q in ms if abs(r - P0) <= 15]
        at_site = [q for r, q in ms if r == P0]
        # base at site
        qp = pr.query_position
        base = a.query_sequence[qp].upper() if (qp is not None and a.query_sequence) else None
        rows.append(dict(name=a.query_name, base=base,
                         bq=int(a.query_qualities[qp]) if qp is not None and a.query_qualities is not None else None,
                         nm=nm, n_alnmis=len(ms), mism_rel_near=near,
                         mism_rel_all=[r - P0 for r, q in ms],
                         is_r1=a.is_read1, is_r2=a.is_read2, rev=a.is_reverse,
                         mapq=int(a.mapping_quality), start=int(a.reference_start),
                         is_alt_name=a.query_name in alt_names))
BF.close()

out = dict(orient_combos={f"r1={k[0]} r2={k[1]} rev={k[2]}": v for k, v in combos.items()},
           ref_reads_with_near_mis=[r for r in rows if not r["is_alt_name"] and r["mism_rel_near"]])
alt_row_summary = [dict(name=r["name"], nm=r["nm"], n_alnmis=r["n_alnmis"],
                        mism_rel_all=r["mism_rel_all"], mapq=r["mapq"]) for r in rows if r["is_alt_name"]]
out["alt_reads"] = alt_row_summary
out["n_ref_reads_with_any_mis_within_15"] = len([r for r in rows if not r["is_alt_name"] and r["mism_rel_near"]])
out["n_ref_reads_total"] = len([r for r in rows if not r["is_alt_name"]])
out["ref_reads_with_near_mis"] = [dict(name=r["name"], base=r["base"], nm=r["nm"], near=r["mism_rel_near"]) for r in rows if not r["is_alt_name"] and r["mism_rel_near"]][:20]
json.dump(out, open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0057/window.json", "w"), indent=2)
print(json.dumps(out, indent=2))