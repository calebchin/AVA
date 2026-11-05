import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor

CHROM, POS0 = "chr14", 85048685 - 1
ALT = "A"

tb = open_tumor()
altreads = []
for read in tb.fetch(CHROM, POS0, POS0 + 1):
    qp_at = None
    for qp, rp in read.get_aligned_pairs(matches_only=True):
        if rp == POS0:
            qp_at = qp
            break
    if qp_at is None:
        continue
    if read.seq[qp_at] == ALT:
        altreads.append(read)

print(f"alt reads: {len(altreads)}")
for r in altreads:
    print(f"ALT {r.query_name} r{'2' if r.is_read2 else '1'} strand={'-' if r.is_reverse else '+'} ref_start={r.reference_start+1} ref_end={r.reference_end} mate_pos={r.next_reference_start+1} mate_rev={r.mate_is_reverse} tlen={r.template_length} flag={r.flag}")
# fetch each mate by position
for r in altreads:
    ms = r.next_reference_start
    for m in tb.fetch(CHROM, ms, ms + 1):
        if m.query_name == r.query_name and (m.is_read1 != r.is_read1):
            qp_at = None
            for qp, rp in m.get_aligned_pairs(matches_only=True):
                if rp == POS0:
                    qp_at = qp
                    break
            if qp_at is None:
                print(f"MATE of {r.query_name}: {m.query_name} r{'2' if m.is_read2 else '1'} does NOT overlap site (span {m.reference_start+1}-{m.reference_end})")
            else:
                print(f"MATE of {r.query_name}: {m.query_name} r{'2' if m.is_read2 else '1'} overlaps site: base={m.seq[qp_at]} bq={m.query_qualities[qp_at]} strand={'-' if m.is_reverse else '+'}")
            break
tb.close()
print("DONE")
