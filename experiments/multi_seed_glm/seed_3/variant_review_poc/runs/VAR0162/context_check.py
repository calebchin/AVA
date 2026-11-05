import sys, json, math
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

VPOS = 83388879  # 1-based

def analyze(name, fh):
    print("=== %s ===" % name)
    # collect read-level dicts at the pileup position
    recs = []
    for col in fh.pileup("chr8", VPOS-1, VPOS, truncate=True, stepper='nofilter'):
        if col.reference_pos != VPOS - 1:
            continue
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            b = aln.query_sequence[qpos] if qpos is not None else None
            q = aln.query_qualities[qpos] if qpos is not None else None
            recs.append(dict(
                qname=aln.query_name, flag=aln.flag,
                start=aln.reference_start, end=aln.reference_end,
                strand='+' if not aln.is_reverse else '-',
                base=b, bq=q, nm=aln.get_tag('NM') if aln.has_tag('NM') else None,
                mq=aln.mapping_quality))
    print("records at site:", len(recs))
    from collections import Counter
    print("bases:", Counter(r['base'] for r in recs))
    # NM distribution split by base
    bybase = {}
    for r in recs:
        bybase.setdefault(r['base'], []).append(r['nm'])
    for b, v in sorted(bybase.items(), key=lambda x: (x[0] is None, x[0])):
        v2 = [x for x in v if x is not None]
        print("  base=%s n=%d NM mean=%.1f median=%s min=%s max=%s" % (
            b, len(v), (sum(v2)/len(v2) if v2 else -1),
            sorted(v2)[len(v2)//2] if v2 else None,
            min(v2) if v2 else None, max(v2) if v2 else None))
    # BQ distribution by base
    for b in set(r['base'] for r in recs):
        qs = sorted(r['bq'] for r in recs if r['base'] == b and r['bq'] is not None)
        if qs:
            print("  base=%s BQ: median=%s mean=%.1f min=%s max=%s" % (
                b, qs[len(qs)//2], sum(qs)/len(qs), qs[0], qs[-1]))
    # reads whose reads contain a C->T mismatch pattern: count mismatches vs ref
    # get reference window around position from ref reads' sequences? We rely on ref base at site.
    # For the 4 alt reads, find all MISMATCH positions vs reference (via NM? need ref seq).
    # Use read itself: count positions where read base differs from ... we don't have ref seq easily;
    # instead gather per-read pileup disagreements across a window (50bp) as alternative view.
    recs.sort(key=lambda r: r['start'])
    return recs

recs_t = analyze('tumor', open_tumor())
# full window mismatch profile for the alt-supporting reads
print("\n=== alt-read full mismatch profile (tumor, 50bp window) ===")
fh = open_tumor()
for r in [x for x in recs_t if x['base'] == 'T']:
    for col in fh.pileup("chr8", VPOS-40, VPOS+40):
        for pr in col.pileups:
            if pr.alignment.reference_start == r['start'] and (pr.alignment.is_reverse != (r['strand'] == '-')):
                pass
# simpler: fetch reads in window and print their aligned mismatches using get_sequence
for aln in fh.fetch("chr8", VPOS-30, VPOS+30):
    if aln.reference_start != r['start'] and False: pass
# instead print per-read the positions of low-quality bases and total mismatches via cigar-free approach
# Build ref seq from tumor REF consensus across the 62 ref reads is overkill; instead
# count, for each read overlapping the site, the number of positions where its BQ < 15 in a 70bp window.
print("low-BQ<15 clusters within reads (proxy for local degradation):")
for aln in fh.fetch("chr8", VPOS-40, VPOS+40):
    qs = aln.query_qualities
    if qs is None: continue
    low = [i for i, q in enumerate(qs) if q < 15]
    if low:
        # map first/last low positions to ref coords
        refpos0 = aln.get_reference_positions()
        lows = [refpos0[i] for i in low if refpos0[i] is not None]
        print("  %s %s start=%d nm=%s bq_at_site_bps... n_lowBQ=%d ref_span(%d..%d) lowBQ_ref=%s..%s" % (
            aln.query_name[:14], '+' if not aln.is_reverse else '-', aln.reference_start,
            aln.get_tag('NM') if aln.has_tag('NM') else None, len(low),
            aln.reference_start + 1, aln.reference_end, min(lows)+1 if lows else -1, max(lows)+1 if lows else -1))