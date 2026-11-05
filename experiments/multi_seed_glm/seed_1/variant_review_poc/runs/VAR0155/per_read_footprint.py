#!/usr/bin/env python
"""VAR0155: per-read mismatch footprints for the 6 tumor alt reads vs ref baseline."""
import sys, statistics as st
from collections import defaultdict
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr5", 30647180
POS0 = POS1 - 1
WIN = 30
ALT_Q = {"K00139:315:HKKFGBBXX:3:1117:1182:28443", "K00139:315:HKKFGBBXX:3:2113:31328:10054",
         "K00139:315:HKKFGBBXX:3:2116:10541:14062", "K00139:315:HKKFGBBXX:5:1209:1081:22641",
         "K00139:315:HKKFGBBXX:5:2223:30282:29585", "K00139:315:HKKFGBBXX:7:1113:31297:16611"}

bt = bam_access.open_tumor()
# NM baseline for all primary reads at the locus
nms, footprints = defaultdict(list), defaultdict(list)
for col in bt.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, stepper="nofilter",
                     max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    p = col.reference_pos
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        qp = pr.query_position
        if qp is None or aln.query_sequence is None:
            continue
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            nm = None
        if aln.query_name in ALT_Q:
            bq = int(aln.query_qualities[qp])
            # base identity check needs reference; approximate: track bases at
            # positions where the read disagrees with locus-consensus is done in
            # window_context.py; here record NM at the locus and any A bases with BQ
            if p == POS0:
                nms["alt"].append(nm)
                footprints[aln.query_name].append(("AT_LOCUS", POS0 + 1, aln.query_sequence[qp].upper(), bq, aln.is_reverse))
        else:
            if p == POS0 and nm is not None:
                nms["other"].append(nm)

alt_nm, other_nm = nms["alt"], nms["other"]
print("alt reads at locus:", len(alt_nm), "NM values:", sorted(alt_nm))
print("other primary reads at locus:", len(other_nm),
      "NM mean=%.2f median=%s frac>=2=%.3f" % (
          st.mean(other_nm), st.median(other_nm),
          sum(1 for v in other_nm if v >= 2) / len(other_nm)))
bt.close()