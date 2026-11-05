#!/usr/bin/env python
"""Fifth pass for VAR0251: window-wide mismatch census (all strands/positions) and
strand-resolved end-dist baseline at the site for tumor + normal."""
import json, sys
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

SITE0 = 61533648 - 1
REFSEQ = "TTTATATGTGTGTGTATAGTTTGTGTGTGCAGTTTACATGTGTGTACTTTGTGTGTGTGGTTTATATGTGTGTATAGTTTTTGTGTGTAGTTTATGAATGTGTACTTTGCGTGGTTTATATGTGCATGTAGTTTGTGTGTGTAGT"
SO = 80
WIN = 100

def refbase(pos0):
    off = SO + (pos0 - SITE0)
    return REFSEQ[off] if 0 <= off < len(REFSEQ) else None

def census(bam, label):
    mm = []            # every non-ref base observation
    site_strand = {"fwd": {"end_le30": [], "end_gt30": []}, "rev": {"end_le30": [], "end_gt30": []}}
    for col in bam.pileup("chr9", SITE0 - WIN, SITE0 + WIN + 1, stepper="nofilter",
                          max_depth=200000, min_base_quality=0):
        r = col.reference_pos
        rb = refbase(r)
        if r == SITE0:
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                    continue
                if pr.query_position is None or aln.query_sequence is None:
                    continue
                q = pr.query_position
                qlen = aln.query_length or len(aln.query_sequence)
                ed = min(q, qlen - 1 - q)
                site_strand["rev" if aln.is_reverse else "fwd"]["end_le30" if ed <= 30 else "end_gt30"].append(
                    (aln.query_sequence[q].upper(), int(aln.query_qualities[q]) if aln.query_qualities else None, int(aln.mapping_quality)))
        if rb is None or r == SITE0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            if pr.query_position is None or aln.query_sequence is None or aln.query_qualities is None:
                continue
            q = pr.query_position
            b = aln.query_sequence[q].upper()
            if b != rb.upper():
                mm.append(dict(pos=r + 1, ref=rb, read=b, bq=int(aln.query_qualities[q]),
                               mapq=int(aln.mapping_quality), rev=aln.is_reverse,
                               qpos=q, qlen=aln.query_length,
                               end_dist=min(q, aln.query_length - 1 - q)))
    n_mm = len(mm)
    hi_bq = [m for m in mm if m["bq"] >= 30]
    out = dict(sample=label, total_mismatch_obs_window=n_mm,
               mismatches_bq30=n_mm and len(hi_bq),
               mismatch_list=mm[:60],
               site_by_strand={k: {kk: v for kk, v in d.items()} for k, d in site_strand.items()})
    return out

tb = bam_access.open_tumor(); nb = bam_access.open_normal()
res = dict(tumor=census(tb, "tumor"), normal=census(nb, "normal"))
nb.close(); tb.close()
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0251/context5.json", "w") as fh:
    json.dump(res, fh, indent=2, default=str)
for s in ("tumor", "normal"):
    d = res[s]
    print(f"== {s}: window mismatch observations (excl site) total={d['total_mismatch_obs_window']} of which BQ>=30: {d['mismatches_bq30']}")
    for m in d["mismatch_list"]:
        print(f"   {m['pos']} ref={m['ref']}->read={m['read']} bq={m['bq']} mapq={m['mapq']} rev={m['rev']} enddist={m['end_dist']}")
    ss = d["site_by_strand"]
    for strand in ("fwd", "rev"):
        for grp in ("end_le30", "end_gt30"):
            vals = ss[strand][grp]
            ng = sum(1 for b, _, _ in vals if b == "G")
            nt = sum(1 for b, _, _ in vals if b == "T")
            print(f"   site {strand}/{grp}: T={nt} G={ng} of {len(vals)}")