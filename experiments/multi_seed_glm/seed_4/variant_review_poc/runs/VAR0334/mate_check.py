import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor

CHROM, POS0 = "chr14", 85048685 - 1
names = ["K00139:315:HKKFGBBXX:5:2226:23137:3637",
         "K00139:315:HKKFGBBXX:1:1207:11931:44388",
         "K00139:315:HKKFGBBXX:3:1222:17534:24311"]

tb = open_tumor()
print("=== primary reads overlapping the site (all, with mate info) ===")
for read in tb.fetch(CHROM, POS0, POS0 + 1):
    idx = None
    for qp, rp in read.get_aligned_pairs(matches_only=True):
        if rp == POS0:
            idx = qp
    if idx is None:
        continue
    b = read.seq[idx]; bq = read.query_qualities[idx]
    if b == "A":
        # ALT read: fetch its mate
        flag = read.flag
        mate_ref = read.next_reference_name if read.next_reference_name else read.reference_name
        print(f"ALT {read.query_name} b={b} bq={bq} mate_start={read.next_reference_start+1} mate_chr={mate_ref} tlen={read.template_length}")
        mate_found = False
        for m in tb.fetch(mate_ref, read.next_reference_start, read.next_reference_start + 1):
            if m.query_name == read.query_name and m.is_read2 != read.is_read2 and m.flag == read.flag + 64 or m.query_name == read.query_name and (m.is_read1 != read.is_read1):
                # find base at POS0 in mate if it overlaps
                mpos = None
                for qp, rp in m.get_aligned_pairs(matches_only=True):
                    if rp == POS0:
                        mpos = qp
                if mpos is not None:
                    print(f"   MATE {m.query_name} strand={'-' if m.is_reverse else '+'} overlaps site: base={m.seq[mpos]} bq={m.query_qualities[mpos]} mapq={m.mapping_quality} len={m.query_length}")
                else:
                    print(f"   MATE {m.query_name} strand={'-' if m.is_reverse else '+'} found but does NOT overlap site (aln {m.reference_start+1}-{m.reference_end})")
                mate_found = True
                break
        if not mate_found:
            print("   MATE not found via fetch")
tb.close()

print()
print("=== mates of alt reads: overlap extent / insertion size ===")
tb = open_tumor()
for read in tb.fetch(CHROM, POS0, POS0 + 1):
    for qp, rp in read.get_aligned_pairs(matches_only=True):
        if rp == POS0:
            idx = qp
    else:
        continue
    pass
tb.close()
