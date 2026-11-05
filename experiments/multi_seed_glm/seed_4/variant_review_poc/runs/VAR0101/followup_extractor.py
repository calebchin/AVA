#!/usr/bin/env python
"""VAR0101 follow-up: compare ref vs alt end-distance distribution, check mate
bases for alt templates, and summarise per-strand error rates near the locus."""
import json, sys, statistics as st
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import pysam, bam_access

CHROM, POS0, REF, ALT = "chr2", 241193888, "C", "T"


def end_dists(bam):
    d = {"fwd": [], "rev": [], "bases_fwd": Counter(), "bases_rev": Counter(), "len": []}
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            qlen = aln.query_length or len(aln.query_sequence)
            ed = min(qpos, qlen - 1 - qpos)
            base = aln.query_sequence[qpos].upper()
            mq = int(aln.mapping_quality)
            if mq < 20:
                continue
            key = "rev" if aln.is_reverse else "fwd"
            d[key].append(ed)
            d["bases_" + key][base] += 1
            d["len"].append(qlen)
    return d


def mate_base(bam, templates):
    out = {}
    for aln in bam.fetch(CHROM, POS0 - 1, POS0 + 700):
        if aln.query_name in templates and not (aln.is_secondary or aln.is_supplementary):
            qpos = None
            for p in aln.get_aligned_pairs(matches_only=True, with_seq=False):
                if p[1] == POS0:
                    qpos = p[0]
                    break
            base = aln.query_sequence[qpos].upper() if qpos is not None else None
            out.setdefault(aln.query_name, []).append(
                dict(base=base, is_rev=aln.is_reverse, read1=aln.is_read1,
                     start=int(aln.reference_start), mq=int(aln.mapping_quality),
                     bq=int(aln.query_qualities[qpos]) if (qpos is not None and aln.query_qualities is not None) else None))
    return out


def main():
    rep = {}
    for name, bam, others in (("tumor", bam_access.open_tumor(), None), ("normal", bam_access.open_normal(), None)):
        d = end_dists(bam)
        # collect alt template names
        templates = set()
        for aln in bam.fetch(CHROM, POS0, POS0 + 1):
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            qpos = None
            for p in aln.get_aligned_pairs(matches_only=True, with_seq=False):
                if p[1] == POS0:
                    qpos = p[0]
                    break
            if qpos is not None and aln.query_sequence[qpos].upper() == ALT:
                templates.add(aln.query_name)
        mb = mate_base(bam, templates) if templates else {}
        ref_ed = d["fwd"] + d["rev"]
        rep[name] = dict(
            alt_bases_fwd=dict(d["bases_fwd"]), alt_bases_rev=dict(d["bases_rev"]),
            med_end_dist=dict(fwd=st.median(d["fwd"]) if d["fwd"] else None,
                              rev=st.median(d["rev"]) if d["rev"] else None,
                              ref_all=st.median(ref_ed) if ref_ed else None),
            frac_le30=dict(fwd=round(sum(1 for x in d["fwd"] if x <= 30) / len(d["fwd"]), 3) if d["fwd"] else None,
                           rev=round(sum(1 for x in d["rev"] if x <= 30) / len(d["rev"]), 3) if d["rev"] else None,
                           ref_all=round(sum(1 for x in ref_ed if x <= 30) / len(ref_ed), 3) if ref_ed else None),
            n_reads=dict(fwd=len(d["fwd"]), rev=len(d["rev"])),
            mate_of_alt_templates=mb,
        )
        bam.close()
        print(f"# {name}: fwd reads={rep[name]['n_reads']['fwd']} bases={dict(d['bases_fwd'])}")
        print(f"         rev reads={rep[name]['n_reads']['rev']} bases={dict(d['bases_rev'])}")
        print(f"         frac_end_dist<=30 fwd={rep[name]['frac_le30']['fwd']} rev={rep[name]['frac_le30']['rev']} ref_all={rep[name]['frac_le30']['ref_all']}")
        if mb:
            for t, recs in mb.items():
                print(f"         template {t}: " + " | ".join(
                    f"{'R' if r['is_rev'] else 'F'} read1={r['read1']} base={r['base']} bq={r['bq']} mq={r['mq']} start={r['start']}" for r in recs))
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0101/extra_evidence2.json", "w") as fh:
        json.dump(rep, fh, indent=2, default=dict)


if __name__ == "__main__":
    main()