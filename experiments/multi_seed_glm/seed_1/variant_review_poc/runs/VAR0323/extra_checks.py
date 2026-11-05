#!/usr/bin/env python
"""Custom extra checks for VAR0323 written by the adjudicator (copy of extractor logic
is separate; this script only opens the two alignment files via bam_access)."""
import json, sys, os, statistics as st
import collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1 = "chr11", 64774081
POS0 = POS1 - 1

def pileup_at(bam, pos0):
    rows = []
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            rows.append(pr)
    return rows

def summary(bam, tag):
    rows = pileup_at(bam, POS0)
    bases = collections.Counter()
    nm_by_base = collections.defaultdict(list)
    alts = []          # full per-read info for alt (T) reads
    for pr in rows:
        aln = pr.alignment
        qpos = pr.query_position
        if qpos is None or aln.query_sequence is None:
            continue
        b = aln.query_sequence[qpos].upper()
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            nm = None
        bases[b] += 1
        nm_by_base[b].append(nm)
    return rows, bases, nm_by_base

# --- neighborhood scan: alt-frequency of any base within +/-10bp (error context) ---
def neighborhood(bam, tag, half=10):
    out = []
    for p0 in range(POS0 - half, POS0 + half + 1):
        cnt = collections.Counter()
        for pr in pileup_at(bam, p0):
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            cnt[aln.query_sequence[qpos].upper()] += 1
        tot = sum(cnt.values())
        top = cnt.most_common()
        refb = top[0][0] if top else None
        nonref = sum(v for b, v in cnt.items() if b != refb)
        out.append((p0 + 1, refb, tot, nonref))
    return out

result = {}

for opener, tag in ((bam_access.open_tumor, "tumor"), (bam_access.open_normal, "normal")):
    bam = opener()
    rows, bases, nm_by_base = summary(bam, tag)
    res = dict(base_counts=dict(bases),
               nm_median_by_base={b: (st.median([x for x in v if x is not None]) if any(x is not None for x in v) else None)
                                  for b, v in nm_by_base.items()},
               nm_dist_by_base={b: sorted(v) for b, v in nm_by_base.items() if b != "A" and len(v) <= 20})
    # per-read detail for every non-ref (non-A) read: mismatches along read around locus
    detail = []
    for pr in rows:
        aln = pr.alignment
        qpos = pr.query_position
        if qpos is None or aln.query_sequence is None:
            continue
        b = aln.query_sequence[qpos].upper()
        if b == "A":
            continue
        try: nm = int(aln.get_tag("NM"))
        except KeyError: nm = None
        try: ref_seq = aln.get_reference_sequence().upper()
        except Exception: ref_seq = ""
        read = aln.query_sequence.upper()
        quals = aln.query_qualities
        # map read offsets -> ref offsets via cigartuples to find all mismatches (M/=/X ops)
        diffs = []
        rpos = aln.reference_start
        rpm = 0
        if aln.cigartuples:
            for op, l in aln.cigartuples:
                if op in (0, 7, 8):  # M/=/X
                    for k in range(l):
                        if rpm + k < len(read) and rpos + k < len(ref_seq) and read[rpm + k] != ref_seq[rpos + k]:
                            diffs.append(dict(ref_rel_pos=rpos + k, ref_base=ref_seq[rpos + k],
                                              read_base=read[rpm + k],
                                              bq=(int(quals[rpm + k]) if quals and rpm + k < len(quals) else None)))
                    rpm += l; rpos += l
                elif op in (1,):  # I
                    rpm += l
                elif op in (2, 3):  # D/N
                    rpos += l
                elif op == 4:
                    rpm += l
        detail.append(dict(name=aln.query_name[:40], base=b,
                           bq=(int(quals[qpos]) if quals else None),
                           mapq=int(aln.mapping_quality), rev=bool(aln.is_reverse),
                           ref_start=int(aln.reference_start), nm=nm,
                           mate_ref_start=(int(aln.next_reference_start) if aln.next_reference_start >= 0 else None),
                           insert_size=int(aln.template_length),
                           read_len=(aln.query_length or len(read)),
                           qpos=qpos, end_dist=min(qpos, (aln.query_length or len(read)) - 1 - qpos),
                           mism=diffs))
    res["non_ref_read_detail"] = detail
    res["neighborhood"] = neighborhood(bam, tag)
    result[tag] = res
    bam.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0323/extra_checks.json", "w") as fh:
    json.dump(result, fh, indent=2)
print(json.dumps(result, indent=2))