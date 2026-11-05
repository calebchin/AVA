import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

POS = 205905833  # 0-based
CHROM = "chr2"

def summarize(handle):
    for r in handle.fetch(CHROM, POS - 60, POS + 60):
        if r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        if not (r.reference_start <= POS < r.reference_end or POS in r.get_reference_positions()):
            continue
        # base at site
        qpos = r.get_reference_positions().index(POS) if POS in r.get_reference_positions() else None
        if qpos is None:
            continue
        base = r.query_sequence[qpos]
        bq = r.query_qualities[qpos]
        yield dict(base=base, bq=bq, strand="-" if r.is_reverse else "+",
                   mapq=r.mapping_quality, nm=r.get_tag("NM") if r.has_tag("NM") else -1,
                   end_dist=min(qpos, len(r.query_sequence) - 1 - qpos))

for name, handle in (("TUMOR", open_tumor()), ("NORMAL", open_normal())):
    rows = list(summarize(handle))
    alts = [r for r in rows if r["base"] == "G"]
    refs = [r for r in rows if r["base"] == "C"]
    nms_ref = sorted(r["nm"] for r in refs)
    import statistics
    print(f"== {name} == n_rows={len(rows)} refC={len(refs)} altG={len(alts)} other={len(rows)-len(refs)-len(alts)}")
    if refs:
        print("  ref NM dist:", collections.Counter(nms_ref), "median:", statistics.median(nms_ref))
        print("  ref end_dist min:", min(r["end_dist"] for r in refs))
    if alts:
        print("  alt:", [(r['strand'], r['bq'], r['end_dist'], r['nm']) for r in alts])