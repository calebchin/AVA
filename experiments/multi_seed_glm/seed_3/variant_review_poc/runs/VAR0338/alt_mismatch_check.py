import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr7", 97951035 - 1
want = {"K00139:315:HKKFGBBXX:5:2126:18234:32416",
        "K00139:315:HKKFGBBXX:7:2118:3009:15961",
        "K00139:315:HKKFGBBXX:1:1220:16204:19934"}
bam = bam_access.open_tumor()
for aln in bam.fetch(CHROM, POS0 - 100, POS0 + 100):
    if aln.query_name in want:
        mism = []
        for q, r in aln.get_aligned_pairs(matches_only=True):
            qb = aln.query_sequence[q].upper()
            rb = aln.get_reference_sequence()[q].upper()  # reference chars aligned to this read
            if qb != rb:
                mism.append(f"{qb}>{rb}@ref{r}")
        print(aln.query_name, "mismatches:", mism)
bam.close()
