#!/usr/bin/env python
# VAR0044 custom probe: dump QNAME/flag/mate info for reads carrying ref or alt
# at chr22:30118352, in tumor and normal. Derived from the shared extractor's
# bam_access helper; runs read-only on the BAMs.
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr22", 30118352, "A", "G"

def probe(path_out, fh, label):
    rows = []
    refn = altn = othern = 0
    for r in fh.fetch(CHROM, POS - 1, POS):
        if r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        pos0 = POS - 1
        if r.reference_start > pos0 or r.reference_end <= pos0:
            continue
        try:
            base = r.query_sequence[pos0 - r.reference_start]
        except Exception:
            continue
        try:
            q = r.query_qualities[pos0 - r.reference_start]
        except Exception:
            q = -1
        if base == REF:
            refn += 1
        elif base == ALT:
            altn += 1
            rows.append(dict(qname=r.query_name, flag=r.flag, strand="-" if r.is_reverse else "+",
                             bq=q, mq=r.mapping_quality, start=r.reference_start + 1,
                             end_dist_ref=POS - (r.reference_start + 1) + 1,
                             nm=r.get_tag("NM") if r.has_tag("NM") else None,
                             clip=r.query_alignment_start + (len(r.query_sequence) - r.query_alignment_end),
                             mate=r.mate_is_mapped, mate_start=(r.next_reference_start + 1),
                             proper=r.is_proper_pair))
        else:
            othern += 1
    print(f"[{label}] ref={refn} alt={altn} other={othern}")
    for d in rows:
        print(f"  alt: {d['qname']} flag={d['flag']} strand={d['strand']} bq={d['bq']} mq={d['mq']} "
              f"start={d['start']} end_dist={d['end_dist_ref']} nm={d['nm']} clip={d['clip']} "
              f"mate_start={d['mate_start']} proper={d['proper']}")

for openfn, label in ((open_tumor, "TUMOR"), (open_normal, "NORMAL")):
    fh = openfn()
    probe(label + "_probe_out.txt", fh, label)
    fh.close()