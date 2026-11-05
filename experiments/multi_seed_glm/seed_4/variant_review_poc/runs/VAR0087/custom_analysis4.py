# Mate positions of alt vs ref reads (tumor) — discordance check
import sys
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr3", 75808336  # 0-based variant position

for name, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    print(f"== {name} ==")
    for a in bam.fetch(CHROM, POS0, POS0 + 1):
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        if a.query_sequence is None:
            continue
        found = None
        for qp, rp in a.get_aligned_pairs(matches_only=True):
            if rp == POS0:
                found = a.query_sequence[qp].upper()
                break
        if found is None:
            continue
        mate_ref = None
        try:
            mate_name = a.next_reference_name
            mate_start = a.next_reference_start + 1
        except Exception:
            mate_name, mate_start = "?", -1
        if found == "A":
            print(f"  ALT read start={a.reference_start+1} MQ={a.mapping_quality} mate={mate_name}:{mate_start} mate_rev={a.mate_is_reverse} proper={a.is_proper_pair} insert={abs(a.template_length)}")
    # summary of ref-read mate positions
    ref_mates = Counter()
    for a in bam.fetch(CHROM, POS0, POS0 + 1):
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        if a.query_sequence is None:
            continue
        base = None
        for qp, rp in a.get_aligned_pairs(matches_only=True):
            if rp == POS0:
                base = a.query_sequence[qp].upper()
                break
        if base == "G":
            try:
                ref_mates[a.next_reference_name] += 1
            except Exception:
                ref_mates["?"] += 1
    print("  REF-read mate chroms:", dict(ref_mates))
    bam.close()