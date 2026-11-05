import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr4", 8147215, "A", "C"  # POS 1-based
out = {}

for name, fh in (("tumor", open_tumor()), ("normal", open_normal())):
    nm_ref = []
    nm_alt = []
    nm_all = []
    alts = []
    mates_same_start = 0
    frag_starts = set()
    for r in fh.fetch(CHROM, POS - 1, POS):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        qual = r.query_qualities
        seq = r.query_sequence
        if nm is not None:
            nm_all.append(nm)
        # find position of query covering POS
        if not r.is_duplicate:
            frag_starts.add(r.reference_start)
        for qs, rs in r.get_aligned_pairs(matches_only=True):
            if rs == POS - 1:
                base = seq[qs]
                bq = qual[qs] if qual else None
                if base == ALT:
                    nm_alt.append(nm)
                    alts.append((r.query_name, r.reference_start, r.next_reference_start, r.is_reverse))
                elif base == REF:
                    nm_ref.append(nm)
                break
    out[name] = {
        "nm_ref_median": sorted(nm_ref)[len(nm_ref)//2] if nm_ref else None,
        "nm_ref_counts": dict(collections.Counter(nm_ref)),
        "nm_alt_counts": dict(collections.Counter(nm_alt)),
        "nm_all_dist": dict(collections.Counter(nm_all)),
        "n_alt_query_hits": len(alts),
        "alt_fragments": sorted(alts),
        "distinct_read_starts_all_reads": len(frag_starts),
    }

print(json.dumps(out, indent=1))