"""Probe 3: NM distribution of ref reads + oxoG-pair orientation of the 6 alt pairs."""
import sys, os, collections, statistics
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bam_access import open_tumor

bam = open_tumor()
POS0 = 61397584 - 1
nms, ends = [], []
for col in bam.pileup("chr15", POS0, POS0 + 1, truncate=True, stepper="nofilter",
                      min_base_quality=0, max_depth=1000000, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    for pus in col.pileups:
        a = pus.alignment
        if a.is_unmapped or a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
            continue
        qp = pus.query_position
        if qp is None or a.query_sequence is None:
            continue
        if a.query_sequence[qp].upper() == "G":
            try:
                nm = int(a.get_tag("NM"))
            except KeyError:
                nm = -1
            nms.append(nm)
            end_dist = min(qp, (a.query_length or len(a.query_sequence)) - 1 - qp)
            ends.append(end_dist)
print("REF reads n=", len(nms), "NM dist=", collections.Counter(nms),
      "median=", statistics.median(nms), "mean= %.2f" % (sum(nms) / len(nms)))
print("REF end_dist: median=", statistics.median(ends), "frac<=30:", sum(1 for e in ends if e <= 30) / len(ends))