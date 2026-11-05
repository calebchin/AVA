import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts')
from bam_access import open_tumor

V0 = 83388878
fh = open_tumor()
alts = set([83388833, 83388840, 83388843, 83388864])  # 0-based starts of the 4 alt reads
for aln in fh.fetch("chr8", V0, V0 + 1):
    if aln.is_secondary or aln.is_supplementary or aln.reference_start not in alts:
        continue
    qs = aln.query_qualities
    rp = aln.get_reference_positions()
    # BQ profile summarized in 10bp bins of the read
    bins = {}
    for i, q in enumerate(qs):
        bins.setdefault(i // 15, []).append(q)
    prof = [(sum(b) / len(b), min(b), max(b)) for b in bins.values()]
    print("%s start=%d len=%d BQbins(mean,min,max)=%s" % (
        aln.query_name[-8:], aln.reference_start + 1, aln.infer_read_length() or len(qs),
        [(round(m, 0), mn, mx) for m, mn, mx in prof]))
    # positions 83388870-83388890 detail
    seg = [(rp[i] + 1 if rp[i] else None, aln.query_sequence[i], qs[i])
           for i in range(len(qs)) if rp[i] and 83388870 <= rp[i] < 83388890]
    print("   83388870-90: %s" % seg)