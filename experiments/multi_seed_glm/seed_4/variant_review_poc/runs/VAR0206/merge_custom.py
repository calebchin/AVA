#!/usr/bin/env python
"""Merge custom derived features into evidence.json (appends 'custom_features')."""
import json, sys, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

chrom, pos1, ref, alt = "chr4", 95717649, "C", "T"
pos0 = pos1 - 1

def summarise(bam, label):
    rows = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_qcfail or aln.is_duplicate:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            s = aln.query_sequence.upper()
            q = aln.query_qualities
            pairs = aln.get_aligned_pairs(with_seq=False)
            refpos = {rp: qp for qp, rp in pairs if qp is not None and rp is not None}
            rows.append(dict(
                base=s[qpos], bq=(int(q[qpos]) if q else None), mapq=int(aln.mapping_quality),
                strand="-" if aln.is_reverse else "+",
                rstart=aln.reference_start, rend=aln.reference_end,
                dL=pos1 - aln.reference_start,
                dR=(aln.reference_end - pos1) if aln.reference_end else None,
                len=aln.query_length,
                nm=lambda: None,
                cigar=aln.cigarstring,
                refwin="".join(s[refpos[rp]] if rp in refpos else "-" for rp in range(pos0-9, pos0+10)),
            ))
        break

    fwd = [r for r in rows if r["strand"] == "+"]
    cliff = [r for r in fwd if r["dR"] is not None and r["dR"] <= 2]
    through = [r for r in fwd if r["dR"] is not None and r["dR"] > 10]
    return dict(
        fwd_reads=len(fwd), fwd_end_at_95717650_dR_le2=len(cliff),
        fwd_end_dR1_cluster=collections.Counter(r["dR"] for r in fwd)[1],
        read_lengths_sharing_Rend_95717650=sorted({r["len"] for r in cliff}),
        cliff_reads=len(cliff),
        cliff_bases=collections.Counter(r["base"] for r in cliff),
        through_reads=len(through),
        through_bases=collections.Counter(r["base"] for r in through),
        alt_reads_detail=[
            dict(strand=r["strand"], bq=r["bq"], mapq=r["mapq"], len=r["len"], dL=r["dL"], dR=r["dR"],
                 cigar=r["cigar"], refwin=r["refwin"])
            for r in rows if r["base"] == alt],
        reverse_reads_c_only={b: c for b, c in collections.Counter(
            r["base"] for r in rows if r["strand"] == "-").items()},
    )

out = {}
bt = bam_access.open_tumor()
out["tumor"] = summarise(bt, "TUMOR"); bt.close()
bn = bam_access.open_normal()
out["normal"] = summarise(bn, "NORMAL"); bn.close()
out["_description"] = dict(
    added_by="VAR0206_extractor probe (probe_cliff.py / probe_ctx.py copies at run dir)",
    dR="distance in bp from variant to the read's aligned RIGHT reference end (forward reads)",
    cliff="forward reads whose aligned end is <=2bp right of the variant: all end at one shared coordinate 95717650 despite read lengths 55-130 (common alignment terminus, not shearing)",
    refwin="read sequence over reference frame variant-9..variant+9, '-' = outside read",
)
for r in out["tumor"]["alt_reads_detail"] + out["normal"]["alt_reads_detail"]:
    r["nm"] = None

# add NM from per-read re-extraction is already in extractor output table; not needed here.

path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0206/evidence.json"
with open(path) as fh:
    ev = json.load(fh)
ev["custom_features"] = out
with open(path, "w") as fh:
    json.dump(ev, fh, indent=2)
print(json.dumps(out, indent=2))