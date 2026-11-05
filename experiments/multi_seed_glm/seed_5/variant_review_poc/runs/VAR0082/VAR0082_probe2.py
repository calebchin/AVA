import sys, statistics, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

chrom, pos, ref, alt = "chr9", 32260558, "A", "C"
pos0 = pos - 1

def probe(handle, name):
    print("="*70); print(name)
    rows = {"alt": [], "ref": []}
    for r in handle.fetch(chrom, pos0, pos):
        if r.is_unmapped or r.is_secondary or r.is_supplementary: continue
        pairs = r.get_aligned_pairs(matches_only=True)
        off = next((q for q, rp in pairs if rp == pos0), None)
        if off is None: continue
        seq = r.query_sequence; qua = r.query_qualities
        base = seq[off]
        grp = "alt" if base == alt else ("ref" if base == ref else "other")
        # count true mismatches among aligned pairs over aligned portion
        mm = 0
        for q, rp in pairs:
            if rp is None or q is None: continue
            fseq = r.get_forward_sequence()
            # forward_sequence is complemented for reverse reads; compare via aligned pairs is complex; use NM tag only
            break
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        # aligned length
        alen = sum(1 for q, rp in pairs if rp is not None)
        rows[grp].append(dict(nm=nm, alen=alen, ctx=seq[max(0,off-6):off]+'['+base+']'+seq[off+1:off+7],
                              mapq=r.mapping_quality, start=r.reference_start, qlen=len(seq),
                              sc_left=r.query_alignment_start, sc_right=len(seq)-r.query_alignment_end,
                              strand='-' if r.is_reverse else '+'))
    for g in ("alt", "ref", "other"):
        rs = rows[g]
        if not rs: continue
        print(f"--- {g} n={len(rs)}")
        if g == "alt":
            for x in rs: print("   ", x)
        else:
            nms = [x["nm"] for x in rs if x["nm"] is not None]
            print("   NM med/mean/max:", statistics.median(nms), round(statistics.mean(nms),2), max(nms))
            print("   mapq<60:", sum(1 for x in rs if x["mapq"]<60))
            print("   ctx ccccc before site:", sum(1 for x in rs if x["ctx"].startswith("ccccc")))
            print("   softclip>0:", sum(1 for x in rs if x["sc_left"]>0 or x["sc_right"]>0))
            lq = [x for x in rs if x["nm"] and x["nm"]>=3]
            print("   ref reads with NM>=3:", len(lq), "of", len(rs))

probe(open_tumor(), "TUMOR")
probe(open_normal(), "NORMAL")
