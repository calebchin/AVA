#!/usr/bin/env python
"""Fetch the 6 tumor ALT reads and their mates; report each mate's base/quality
at chr2:240185712 when the mate covers it."""
import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr2", 240185712 - 1

bam = bam_access.open_tumor()
alt_names = set()
alts = []
for r in bam.fetch(CHROM, POS0, POS0 + 1):
    if r.mapping_quality >= 0:
        pass
    # base at site
    base = bq = None
    if r.reference_start <= POS0 and r.reference_end and r.reference_end > POS0:
        for qp, rp in r.get_aligned_pairs():
            if rp == POS0 and qp is not None:
                base = r.query_sequence[qp].upper()
                bq = int(r.query_qualities[qp])
                break
    if base == "G":
        alts.append(r)

for r in alts:
    info = dict(name=r.query_name, is_rev=r.is_reverse, mq=r.mapping_quality,
                start=r.reference_start + 1, end=r.reference_end,
                tlen=r.template_length, pair_proper=r.is_proper_pair,
                mate_start=r.next_reference_start + 1)
    # find mate
    mate_info = None
    for m in bam.fetch(CHROM, max(r.next_reference_start, POS0), max(r.next_reference_start, POS0) + 1):
        if m.query_name == r.query_name and m.is_read1 != r.is_read1:
            mb = mbq = None
            if m.reference_start <= POS0 and m.reference_end and m.reference_end > POS0:
                for qp, rp in m.get_aligned_pairs():
                    if rp == POS0 and qp is not None:
                        mb = m.query_sequence[qp].upper()
                        mbq = int(m.query_qualities[qp])
                        break
                mate_info = dict(covers_site=True, base=mb, bq=mbq, mq=m.mapping_quality,
                                 is_rev=m.is_reverse, start=m.reference_start + 1,
                                 end=m.reference_end)
            else:
                mate_info = dict(covers_site=False, start=m.reference_start + 1,
                                 end=m.reference_end, mq=m.mapping_quality)
            break
    info["mate"] = mate_info
    print(json.dumps(info))

bam.close()