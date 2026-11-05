# Modified copy of the shared extractor's helper usage: custom per-read inspection
# for VAR0161 chr13:67605863 C>T. Changes vs shared script: this is a bespoke
# read-level view (fragment identity, CIGAR, mismatch positions, sequence context,
# nearby pileup context) rather than aggregate feature computation.
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

import pysam

CHROM, POS, REF, ALT = "chr13", 67605863, "C", "T"
pos0 = POS - 1

def inspect(label, path_fn):
    f = path_fn()
    print(f"===== {label} =====")
    alt_reads = []
    ref_reads = []
    for r in f.fetch(CHROM, pos0 - 200, pos0 + 200):
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary or r.reference_start is None or r.reference_end is None:
            continue
        if r.reference_start <= pos0 < r.reference_end:
            try:
                base = r.query_sequence[pos0 - r.reference_start]
            except Exception:
                base = "?"
            if base == ALT and r.query_qualities is not None:
                alt_reads.append(r)
            ref_reads.append(r)
    print(f"alt reads at site: {len(alt_reads)}")
    for r in alt_reads:
        qpos = pos0 - r.reference_start
        print(f"--- {r.query_name} flag={r.flag} start={r.reference_start+1} cig={r.cigarstring} "
              f"MQ={r.mapping_quality} len={r.infer_read_length()} mate_start={r.next_reference_start+1} tlen={r.template_length}")
        print(f"    base={r.query_sequence[qpos]} BQ={r.query_qualities[qpos]} qpos={qpos+1}/{r.infer_read_length()} "
              f"strand={'+' if not r.is_reverse else '-'} NM={r.get_tag('NM') if r.has_tag('NM') else None}")
        # show mismatch positions vs ref
        pairs = r.get_aligned_pairs(with_seq=True)
        mism = [(p[0]+1, r.query_sequence[p[0]], p[1]) for p in pairs if p[0] is not None and p[1] is not None and isinstance(p[1], str) and r.query_sequence[p[0]].upper() != p[1].upper()]
        md = r.get_tag("MD") if r.has_tag("MD") else None
        print(f"    MD={md}")
        print(f"    mismatches(qpos,baseref): {mism}")
        print(f"    seq: {r.query_sequence}")
        print(f"    bqs: {list(r.query_qualities)}")
    # ref reads near same start?
    print(f"ref reads count: {len(ref_reads)}")
    # reconstruct local reference context from ref reads using MD
    from collections import Counter
    ctx = Counter()
    for r in ref_reads[:400]:
        if not r.has_tag("MD"):
            continue
        md = r.get_tag("MD")
        # consensus ref sequence around site from one long aligned read
    # simply print MD+NM of a high-BQ ref read spanning site
    printed = 0
    for r in ref_reads:
        qpos = pos0 - r.reference_start
        if 0 <= qpos < r.infer_read_length() and r.mapping_quality == 60 and not r.is_reverse and printed < 8:
            print(f"REFR {r.query_name} start={r.reference_start+1} cig={r.cigarstring} NM={r.get_tag('NM') if r.has_tag('NM') else None} MD={r.get_tag('MD') if r.has_tag('MD') else None}")
            print(f"     seq: {r.query_sequence}")
            printed += 1
    # overlapping-pair check: distinct fragment qnames among alt
    print("alt qnames:", [r.query_name for r in alt_reads])
    f.close()

inspect("TUMOR", open_tumor)
inspect("NORMAL", open_normal)