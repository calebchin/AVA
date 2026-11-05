#!/usr/bin/env python
"""Corrected read-edge analysis for chr20:40726689 C>T.
Key fact: pysam reference_end (0-based exclusive) numerically equals the 1-based
position of the read's LAST aligned base. Question: among reads whose last aligned
base is exactly one base downstream of the variant (i.e. the variant falls at the
penultimate aligned base), what is the REF/ALT composition at the variant site?
"""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr20", 40726689, "C", "T"
POS0 = POS1 - 1


def scan(bam, tag):
    comp_at_edge = collections.Counter()   # (base at variant site) for reads ending at 1bp past the site
    comp_all = collections.Counter()
    edge_last_base = collections.Counter()  # base carried at the read's own final aligned base
    n = 0
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            n += 1
            base = aln.query_sequence[qpos].upper()
            comp_all[base] += 1
            last_ref_1based = aln.reference_end  # 1-based position of last aligned base
            qlen = aln.query_length or len(aln.query_sequence)
            if qpos == qlen - 2:  # variant is penultimate aligned base
                comp_at_edge[base] += 1
                last_base_qpos = qlen - 1
                # the read's own 3' base maps to ref POS1+1; record the base it carries
                edge_last_base[aln.query_sequence[last_base_qpos].upper()] += 1
    n_alt = comp_all[ALT]
    print(f"--- {tag} (n={n}) ---")
    print(f"  base at variant site, ALL reads: {dict(comp_all)}  (ALT total={n_alt})")
    print(f"  base at variant site among reads where variant is PENULTIMATE aligned base (qpos==qlen-2): "
          f"{dict(comp_at_edge)}  -> ALT share of penultimate-edge reads: "
          f"{comp_at_edge[ALT]}/{comp_at_edge[REF]+comp_at_edge[ALT]+sum(v for k,v in comp_at_edge.items() if k not in (REF,ALT))}")
    print(f"  base carried at the read's own 3' terminal base among those reads: {dict(edge_last_base)}")


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    scan(bt, "TUMOR")
    scan(bn, "NORMAL")
    bt.close(); bn.close()


if __name__ == "__main__":
    main()