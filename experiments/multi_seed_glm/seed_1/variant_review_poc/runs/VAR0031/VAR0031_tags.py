#!/usr/bin/env python
"""VAR0031: check alternate-placement tags (XA/SA/X0/X1) on the 3 tumor alt reads
vs a sample of ref reads, and the MAPQ distribution of ALL reads at the locus."""
import sys
from collections import Counter
SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access

ALT_QNAMES = {
    "K00139:315:HKKFGBBXX:1:1106:30770:35739",
    "K00139:315:HKKFGBBXX:5:2109:1974:27951",
    "K00139:315:HKKFGBBXX:5:1202:29856:22905",
}
POS0 = 73231719


def tags(aln):
    d = {}
    for t in ("XA", "SA", "X0", "X1", "XT", "NM"):
        try:
            d[t] = aln.get_tag(t)
        except KeyError:
            pass
    return d


def go(bam, label):
    mqs = Counter()
    alt_seen = []
    ref_lowmq = 0
    ref_rows = []
    for col in bam.pileup("chr2", POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary:
                continue
            mqs[int(aln.mapping_quality)] += 1
            qp = pr.query_position
            base = aln.query_sequence[qp].upper() if (qp is not None and aln.query_sequence) else None
            if aln.query_name in ALT_QNAMES and base == "G":
                alt_seen.append((aln.query_name, int(aln.mapping_quality), tags(aln),
                                 aln.cigarstring, bool(aln.is_duplicate), aln.is_qcfail))
            elif base == "C":
                if int(aln.mapping_quality) < 60:
                    ref_lowmq += 1
                    ref_rows.append((aln.query_name, int(aln.mapping_quality), tags(aln)))
    print(f"{label}: MAPQ distribution of all reads at locus: {dict(sorted(mqs.items(), reverse=True))}")
    print(f"{label}: ref(C) reads with MAPQ<60: {ref_lowmq}")
    for r in ref_rows:
        print("    ref lowMQ:", r)
    print(f"{label}: ALT reads with tags:")
    for r in alt_seen:
        print("    ", r)


bt = bam_access.open_tumor()
bn = bam_access.open_normal()
go(bt, "TUMOR ")
go(bn, "NORMAL")
bt.close(); bn.close()