#!/usr/bin/env python
"""Probe for VAR0198 chr15:54556870 G>A, v2.
Single pileup sweep over +-30bp; MD-tag based per-read mismatch positions;
per-position nonref context; alt read details incl. mate start and read name.
"""
import sys, collections, re
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM = "chr15"
POS0 = 54556869  # 0-based pos for chr15:54556870
WIN = 30

def md_mismatch_positions(aln):
    """Set of reference positions (0-based) where MD tag indicates a mismatch, plus indels."""
    try:
        md = aln.get_tag("MD")
    except KeyError:
        return None, None, None
    mm = []
    rp = aln.reference_start
    i = 0
    while i < len(md):
        c = md[i]
        if c.isdigit():
            j = i
            while j < len(md) and (md[j].isdigit() or md[j] == '-'):
                j += 1
            rp += int(md[i:j])
            i = j
            continue
        if c == '^':
            i += 1
            del_letters = ""
            while i < len(md) and md[i].isalpha():
                del_letters += md[i]
                i += 1
            yield_del = rp
            rp += len(del_letters)
            continue
        if c.isalpha():
            bases = ""
            while i < len(md) and md[i].isalpha():
                bases += md[i]
                i += 1
            for k in range(len(bases)):
                mm.append(rp + k)
            rp += len(bases)
            continue
        i += 1
    return mm, rp, md  # caller can also scan cigartuples for indels


def sweep(bam, tag):
    print(f"== {tag} ==")
    pos_counts = collections.defaultdict(collections.Counter)
    pos_depth = collections.Counter()
    pos_indels = collections.defaultdict(collections.Counter)
    alt_reads = []
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, stepper="nofilter",
                          max_depth=200000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            if pr.query_position is not None:
                b = a.query_sequence[pr.query_position].upper()
                pos_counts[p][b] += 1
                pos_depth[p] += 1
            if pr.indel:
                pos_indels[p]["ins%d" % pr.indel] += 1
            if pr.is_del:
                pos_indels[p]["del"] += 1
            if p == POS0 and pr.query_position is not None:
                b = a.query_sequence[pr.query_position].upper()
                if b == "A":
                    mm, _, md = md_mismatch_positions(a)
                    ins_count = sum(l for op, l in (a.cigartuples or []) if op == 1)
                    del_count = sum(l for op, l in (a.cigartuples or []) if op == 2)
                    qlen = a.infer_read_length()
                    q = pr.query_position
                    alt_reads.append(dict(
                        name=a.query_name, strand=("-" if a.is_reverse else "+"),
                        mapq=int(a.mapping_quality),
                        bq=int(a.query_qualities[q]) if a.query_qualities else None,
                        start=int(a.reference_start), end=int(a.reference_end),
                        qpos=q, dist_end=min(q, qlen - 1 - q),
                        mm=mm, md=md, has_md=md is not None,
                        ins=ins_count, dele=del_count,
                        mate_start=(int(a.next_reference_start) if a.is_paired and a.mate_is_mapped else None),
                        nm=(int(a.get_tag("NM")) if a.has_tag("NM") else None)))
    print("-- per-position counts (depth>=15) --")
    for p in sorted(pos_depth):
        if pos_depth[p] >= 15:
            c = dict(pos_counts[p])
            major = max(c, key=c.get)
            nonref = pos_depth[p] - max(c.values())
            mark = " <== VAR" if p == POS0 else ""
            print(f"  {p-POS0:+4d} pos={p} depth={pos_depth[p]:3d} counts={c} major={major} nonref_frac={nonref/pos_depth[p]:.2f}{mark}")
    print("-- indels in window --")
    for p in sorted(pos_indels):
        print(f"  {p-POS0:+4d} pos={p} {dict(pos_indels[p])}")
    print(f"-- alt reads at VAR position: n={len(alt_reads)} --")
    for r in alt_reads:
        mm_rel = sorted([(m - POS0) for m in r["mm"]]) if r["mm"] is not None else None
        print(f"  {r['name']} {r['strand']} mq={r['mapq']} bq={r['bq']} aln={r['start']}-{r['end']} "
              f"dist_end={r['dist_end']} NM={r['nm']} ins={r['ins']} del={r['dele']} "
              f"mate_start={r['mate_start']} md_mismatch_rel_offsets={mm_rel}")
    return alt_reads


def main():
    bt = open_tumor()
    alt_t = sweep(bt, "TUMOR")
    bt.close()
    bn = open_normal()
    alt_n = sweep(bn, "NORMAL")
    bn.close()
    names_n = {r["name"] for r in alt_n}
    print("tumor alt read names found in normal:", sorted(names_t := {r["name"] for r in alt_t} & names_n))


if __name__ == "__main__":
    main()