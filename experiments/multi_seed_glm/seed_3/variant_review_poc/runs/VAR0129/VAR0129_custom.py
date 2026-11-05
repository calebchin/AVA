#!/usr/bin/env python
"""Custom read-level views for VAR0129 chr1:57432684 C>T (extends the shared extractor,
runs only in this workdir). Views: (1) tumor ref-read NM distribution for comparison;
(2) per-read flags/mate/read1-vs-read2 for ref and alt reads; (3) +-4bp sequence context
around the site from reads at this position (as observed), to check for a localized
low-quality/mismatched stretch in the alt reads."""
import os, sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr1", 57432684, "C", "T"
POS0 = POS1 - 1
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence.json")

def view(bam, label):
    reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                # del/skip or no seq
                reads.append(dict(base=None, bq=None, nm=None, rev=bool(aln.is_reverse),
                                  mate_rev=(aln.mate_is_reverse),
                                  r1=(aln.is_read1), r2=(aln.is_read2), qpos=None, qlen=None,
                                  ctx=None, mapq=int(aln.mapping_quality),
                                  start=int(aln.reference_start), dup=bool(aln.is_duplicate)))
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            qlen = aln.query_length or len(aln.query_sequence)
            lo = max(0, qpos - 4); hi = min(len(aln.query_sequence), qpos + 5)
            ctx = aln.query_sequence[lo:hi].upper()
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            reads.append(dict(base=base, bq=bq, nm=nm, rev=bool(aln.is_reverse),
                              mate_rev=(aln.mate_is_reverse),
                              r1=bool(aln.is_read1), r2=bool(aln.is_read2), qpos=qpos,
                              qlen=qlen, ctx=ctx, mapq=int(aln.mapping_quality),
                              start=int(aln.reference_start), dup=bool(aln.is_duplicate),
                              qcfail=bool(aln.is_qcfail)))
    prim = [r for r in reads if r["base"] is not None and not r["dup"]]
    ref_r = [r for r in prim if r["base"] == REF]
    alt_r = [r for r in prim if r["base"] == ALT]
    oth_r = [r for r in prim if r["base"] not in (REF, ALT)]

    def nm_dist(rs):
        d = {}
        for r in rs:
            if r["nm"] is None:
                d["NA"] = d.get("NA", 0) + 1
            else:
                d[r["nm"]] = d.get(r["nm"], 0) + 1
        return dict(sorted(d.items(), key=lambda kv: str(kv[0])))

    def bq_hist(rs):
        d = {}
        for r in rs:
            d[r["bq"]] = d.get(r["bq"], 0) + 1
        return dict(sorted(d.items(), key=lambda kv: kv[0]))

    out = dict(label=label, depth=len(prim), ref=len(ref_r), alt=len(alt_r), other=len(oth_r),
               ref_nm_dist=nm_dist(ref_r), alt_nm_dist=nm_dist(alt_r),
               ref_bq_hist=bq_hist(ref_r), alt_bq_hist=bq_hist(alt_r),
               ref_fwd_rev=[sum(1 for r in ref_r if not r["rev"]), sum(1 for r in ref_r if r["rev"])],
               alt_fwd_rev=[sum(1 for r in alt_r if not r["rev"]), sum(1 for r in alt_r if r["rev"])],
               alt_detail=[dict(rev=r["rev"], mate_rev=r["mate_rev"], r1=r["r1"], r2=r["r2"],
                                bq=r["bq"], nm=r["nm"], qpos=r["qpos"], qlen=r["qlen"],
                                qpos_frac=(round(r["qpos"] / (r["qlen"] - 1), 3) if r["qlen"] else None),
                                ctx=r["ctx"], start=r["start"]) for r in alt_r],
               ref_ctx_sample=[r["ctx"] for i, r in enumerate(ref_r) if i < 40],
               alt_dup_only=sum(1 for r in reads if r["base"] == ALT and r["dup"]),
               del_skip=sum(1 for r in reads if r["base"] is None))
    return out

report = dict(variant_id="VAR0129_custom", note="custom view only; extends extractor; no labels")
bt, bn = bam_access.open_tumor(), bam_access.open_normal()
report["tumor"] = view(bt, "tumor"); bt.close()
report["normal"] = view(bn, "normal"); bn.close()
report["normal_alt_detail"] = report["normal"]["alt_detail"]

# merge custom features into evidence.json as an extra key, keep extractor output intact
with open(OUT) as fh:
    ev = json.load(fh)
ev["custom_view"] = {k: report[k] for k in ("tumor", "normal")}
with open(OUT, "w") as fh:
    json.dump(ev, fh, indent=2)

for lab in ("tumor", "normal"):
    v = report[lab]
    print(f"== {lab}: depth={v['depth']} ref={v['ref']} alt={v['alt']} other={v['other']} delskip={v['del_skip']}")
    print("   ref_nm_dist:", v["ref_nm_dist"], " alt_nm_dist:", v["alt_nm_dist"])
    print("   alt fwd/rev:", v["alt_fwd_rev"])
    print("   alt_detail:", json.dumps(v["alt_detail"]))
    if lab == "tumor":
        print("   ref_bq_hist_lowend(<25):", {k: c for k, c in v["ref_bq_hist"].items() if k < 25})