#!/usr/bin/env python
"""Profile minority-base read populations at 29359345 (G>T), 29359346 (G>A),
29359263 (G>T), 29359310 (T>A) in tumor and normal: strand, MQ, NM, BQ of the
minority-carrying reads vs the majority reads at each position.
"""
import sys, collections
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

SITES = {"29359345:G>T": (29359344, "G", "T"),
         "29359346:G>A": (29359345, "G", "A"),
         "29359263:G>T": (29359262, "G", "T"),
         "29359310:T>A": (29359309, "T", "A")}


def reads_at(bam, pos0):
    out = []
    for col in bam.pileup("chr20", pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate:
                continue
            qpos = pr.query_position
            if qpos is None or not a.query_sequence:
                out.append(dict(base=None))
                continue
            try: nm = int(a.get_tag("NM"))
            except KeyError: nm = None
            out.append(dict(base=a.query_sequence[qpos].upper(),
                            bq=int(a.query_qualities[qpos]) if a.query_qualities else None,
                            mq=int(a.mapping_quality), nm=nm, rev=a.is_reverse,
                            qpos0=qpos, qlen=len(a.query_sequence), qname=a.query_name))
    return out


def summarize(tag, bam):
    for label, (pos0, ref, alt) in SITES.items():
        reads = reads_at(bam, pos0)
        alt_r = [r for r in reads if r.get("base") == alt]
        ref_r = [r for r in reads if r.get("base") == ref]
        desc = lambda g: (f"n={len(g)} rev={sum(1 for r in g if r.get('rev'))} "
                          f"mq_med={sorted(r['mq'] for r in g)[len(g)//2] if g else None} "
                          f"mq0={sum(1 for r in g if r.get('mq')==0)} "
                          f"nm_med={sorted(r['nm'] for r in g)[len(g)//2] if g and all(r.get('nm') is not None for r in g) else None} "
                          f"bq_med={sorted(r['bq'] for r in g)[len(g)//2] if g else None}")
        print(f"  {tag} {label}: ALT {desc(alt_r)} | REF {desc(ref_r)}")
    print()


bt = bam_access.open_tumor()
bn = bam_access.open_normal()
summarize("TUMOR", bt)
summarize("NORMAL", bn)

# extra: for normal, list qnames of reads carrying A at 29359346 and T at 29359345
def qnames_of(bam, label, pos0, base):
    names = []
    for r in reads_at(bam, pos0):
        if r.get("base") == base:
            names.append((r["qname"], r["mq"], r["nm"], "rev" if r["rev"] else "fwd"))
    print(f"  {label} {base} readers: {names}")

qnames_of(bn, "NORMAL 29359346", 29359345, "A")
qnames_of(bn, "NORMAL 29359263", 29359262, "T")
qnames_of(bn, "NORMAL 29359310", 29359309, "A")