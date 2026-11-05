#!/usr/bin/env python
"""Context check 2: read-length and R1/R2 configuration at the site, T vs C at
31034173/31034176/31034180, and how many short R2 reads are ref vs alt.
Evidence-only."""
import os, sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr19", 31034174
POS0 = POS - 1
REF, ALT = "C", "T"
NEIGHBORS = {31034173: "C", 31034176: "C", 31034180: "A", 31034182: "G"}
EXTRA = [31034161]

def at_site(a):
    for qpos, rpos in a.get_aligned_pairs():
        if rpos == POS0:
            return qpos
    return None

def run(name, bam):
    reads = [a for a in bam.fetch(CHROM, POS0 - 250, POS0 + 250)
             if not (a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail)]
    lens = collections.Counter()
    conf = collections.Counter()   # (strand, read1) x base
    by_len_base = collections.Counter()
    neighbor_T = collections.Counter()
    detail = []
    for a in reads:
        qp = at_site(a)
        if qp is None:
            continue
        b = a.query_sequence[qp].upper()
        key = ("fwd" if not a.is_reverse else "rev", "R1" if a.is_read1 else "R2", len(a.query_sequence))
        lens[len(a.query_sequence)] += 1
        conf[(key[0], key[1], b)] += 1
        by_len_base[(len(a.query_sequence), b)] += 1
        # neighbor mismatches for every read
        mms = []
        for qpos, rpos, rb in a.get_aligned_pairs(matches_only=True, with_seq=True):
            if rb and qpos is not None and rpos + 1 in set(NEIGHBORS) | set(EXTRA):
                if a.query_sequence[qpos].upper() != rb.upper():
                    bq = int(a.query_qualities[qpos]) if a.query_qualities is not None else None
                    mms.append((rpos + 1, rb.upper(), a.query_sequence[qpos].upper(), bq))
        if mms:
            neighbor_T[(b, tuple(sorted(m[0] for m in mms)))] += 1
        detail.append(dict(len=len(a.query_sequence), base=b, strand="fwd" if not a.is_reverse else "rev",
                           r1=a.is_read1, qpos=qp, mms=[(m[0], m[2]) for m in mms]))
    print(f"== {name}: reads at site={sum(lens.values())}")
    print("  read-length histogram:", dict(sorted(lens.items())))
    print("  base by (strand,R1/R2):", dict(conf))
    print("  alt/other reads by read length:", {k: v for k, v in by_len_base.items() if k[1] != REF})
    print("  reads with neighbor mismatches (base, mismatch positions):", dict(neighbor_T))
    short = [d for d in detail if d["len"] <= 70]
    sb = collections.Counter((d["base"], d["strand"], "R1" if d["r1"] else "R2") for d in short)
    print("  short(<=70bp) reads base by conf:", dict(sb))
    return detail

def main():
    bt = bam_access.open_tumor()
    run("tumor", bt); bt.close()
    bn = bam_access.open_normal()
    run("normal", bn); bn.close()

if __name__ == "__main__":
    main()