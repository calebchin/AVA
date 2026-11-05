#!/usr/bin/env python
"""Custom extra evidence for VAR0105 (modified copy of shared extractor logic).
Additional features I judged relevant:
  1. ref-read NM/mq/bq comparison vs alt reads (is NM med=4 abnormal vs ref?).
  2. full base composition + alt-allele counts across a +/-10bp window in tumor
     (neighboring mismatch context: local damage vs clean site).
  3. qpos (cycle position) of the alt base within each alt read.
  4. alt reads' insertion/deletion/clip summary (CIGAR), mate info.
Run only in this directory; uses venv python -I.
"""
import json, os, sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr5", 65909012
POS0 = POS1 - 1
REF, ALT = "A", "T"
W = 10  # window bp

out = {}

def profile(path_fn):
    bam = path_fn()
    recs = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            r = dict(name=aln.query_name, rev=aln.is_reverse,
                     mapq=int(aln.mapping_quality), start=int(aln.reference_start))
            if qpos is not None and aln.query_sequence is not None:
                r["base"] = aln.query_sequence[qpos].upper()
                r["bq"] = int(aln.query_qualities[qpos]) if aln.query_qualities else None
                qlen = aln.query_length or len(aln.query_sequence)
                r["end_dist"] = min(qpos, qlen - 1 - qpos)
                r["qpos"] = qpos
                r["qlen"] = qlen
            try:
                r["nm"] = int(aln.get_tag("NM"))
            except KeyError:
                r["nm"] = None
            r["cigar"] = aln.cigarstring
            recs.append(r)
    bam.close()
    return recs

t = profile(bam_access.open_tumor)
prim = [r for r in t if not (r.get("is_dup") or r.get("is_sec") or r.get("is_supp"))]
alt = [r for r in prim if r.get("base") == ALT]
ref = [r for r in prim if r.get("base") == REF]

def agg(v):
    v = [x for x in v if x is not None]
    return dict(n=len(v), mean=round(st.mean(v), 2) if v else None,
                median=st.median(v) if v else None,
                min=min(v) if v else None, max=max(v) if v else None)

out["nm_ref_reads"] = agg([r["nm"] for r in ref])
out["nm_alt_reads"] = agg([r["nm"] for r in alt])
out["end_dist_ref"] = agg([r.get("end_dist") for r in ref])
out["bq_dist_ref"] = agg([r.get("bq") for r in ref])
out["alt_read_detail"] = alt
# ref-read NM>=4 fraction
out["ref_frac_nm_ge4"] = round(sum(1 for r in ref if (r["nm"] or 0) >= 4) / max(1, len(ref)), 3)

# window base context
def window(bam):
    counts = {}
    for col in bam.pileup(CHROM, POS0 - W, POS0 + W + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        p = col.reference_pos + 1
        c = counts.setdefault(p, {})
        for pr in col.pileups:
            q = pr.query_position
            if q is None or pr.alignment.query_sequence is None:
                continue
            b = pr.alignment.query_sequence[q].upper()
            c[b] = c.get(b, 0) + 1
    bam.close()
    return {p: c for p, c in sorted(counts.items())}

bt = bam_access.open_tumor()
out["tumor_window_bases"] = window(bt)
bn = bam_access.open_normal()
out["normal_window_bases"] = window(bn)

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "extra_evidence.json"), "w") as fh:
    json.dump(out, fh, indent=2)

print("NM ref:", out["nm_ref_reads"], " frac NM>=4:", out["ref_frac_nm_ge4"])
print("NM alt:", out["nm_alt_reads"])
print("end_dist ref:", out["end_dist_ref"])
print("bq ref:", out["bq_dist_ref"])
print("alt reads:", json.dumps(alt, indent=1))
# non-ref bases in window near locus
tw = out["tumor_window_bases"]
for p in range(POS1 - 5, POS1 + 6):
    c = tw.get(p, {})
    tot = sum(c.values())
    nnr = {b: n for b, n in c.items() if b not in ("A", "C", "G", "T")}
    print(p, "tot", tot, "detail", c)