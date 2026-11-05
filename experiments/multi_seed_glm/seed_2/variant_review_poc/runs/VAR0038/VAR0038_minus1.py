#!/usr/bin/env python
"""VAR0038 follow-up: characterize the rel -1 co-mismatch at 112935313 and the
NM>=3 alt reads. Read-level only."""
import json, sys
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

POS0 = 112935314 - 1
MINUS1 = POS0 - 1  # 112935313
OUT = {}

def pile(bam, pos0):
    """return list of (aln, qpos, base, bq) at pos0 for primary nondup reads"""
    recs = []
    for col in bam.pileup(bam.references[0] and "chr8", pos0, pos0 + 1, truncate=True,
                          stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            if qpos is None or aln.query_sequence is None:
                continue
            recs.append((aln, qpos))
    return recs

for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    # base at -1 for reads grouped by base AT POS0
    at_site = pile(bam, POS0)
    groups = {}
    md_ref_m1 = None
    for aln, qpos in at_site:
        # find query offset of MINUS1 and its MD reference base via aligned pairs
        q_m1 = r_m1 = None
        for q, r, rb in aln.get_aligned_pairs(with_seq=True):
            if r == POS0:
                pass
            if r == MINUS1:
                q_m1, r_m1, md_ref_m1 = q, r, (rb.upper() if rb else None)
        b_site = aln.query_sequence[qpos].upper()
        bq_site = int(aln.query_qualities[qpos]) if aln.query_qualities else None
        if q_m1 is not None:
            b_m1 = aln.query_sequence[q_m1].upper()
            bq_m1 = int(aln.query_qualities[q_m1]) if aln.query_qualities else None
        else:
            b_m1, bq_m1 = None, None  # deletion/skip at -1
        key = b_site
        groups.setdefault(key, []).append((b_m1, bq_m1, "-" if aln.is_reverse else "+", int(aln.get_tag("NM")) if aln.has_tag("NM") else None))
    md_ref_site = None
    for q, r, rb in at_site[0][0].get_aligned_pairs(with_seq=True):
        if r == POS0:
            md_ref_site = rb.upper() if rb else None
    # alt-read extra mismatches for NM>=3 reads: positions + bq
    extra = []
    for aln, qpos in at_site:
        b_site = aln.query_sequence[qpos].upper()
        if b_site != "A":
            continue
        nm = int(aln.get_tag("NM")) if aln.has_tag("NM") else None
        if nm is not None and nm >= 3:
            for q, r, rb in aln.get_aligned_pairs(with_seq=True):
                if q is None or r is None or rb is None or r == POS0:
                    continue
                qb = aln.query_sequence[q].upper()
                rbs = rb.upper()
                if qb != rbs:
                    extra.append(dict(rel=r - POS0, ref=rbs, qry=qb,
                                      bq=int(aln.query_qualities[q])))
    # -1 allele overall burden in this sample (independent of site base)
    at_m1 = pile(bam, MINUS1)
    m1_bases = {}
    for aln, qpos in at_m1:
        b = aln.query_sequence[qpos].upper()
        m1_bases[b] = m1_bases.get(b, 0) + 1
    OUT[tag] = dict(
        md_ref_base_at_site=md_ref_site, md_ref_base_at_minus1=md_ref_m1,
        groups_by_site_base={k: dict(
            n=len(v),
            minus1_base_counts={b: sum(1 for x in v if x[0] == b) for b in {x[0] for x in v}},
            minus1_bq_list=sorted({x[1] for x in v if x[1] is not None}),
        ) for k, v in groups.items()},
        m1_pos_pileup_all_reads=m1_bases, n_at_m1=len(at_m1),
        alt_reads_nm_ge3_extra_mismatches=extra,
    )
    bam.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0038/derived_raw.json", "w") as fh:
    json.dump(OUT, fh, indent=1)
print(json.dumps(OUT, indent=1))