import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr11", 70349167, "T", "A"
pos0 = POS - 1

def probe(handle, name):
    out = []
    for r in handle.fetch(CHROM, pos0, pos0 + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        pairs = r.get_aligned_pairs(matches_only=False)
        base, bq = None, None
        for qpos, rpos in pairs:
            if rpos == pos0 and qpos is not None:
                base = seq[qpos]
                bq = int(qual[qpos]) if qual is not None else None
        # count mismatches vs ref via cigar MD unavailable; use NM tag
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        out.append(dict(name=name, qname=r.query_name[:20], strand="+" if not r.is_reverse else "-",
                        start=r.reference_start, mapq=r.mapping_quality, nm=nm,
                        base=base, bq=bq, end_dist=min(rpos_off for rpos_off in [abs(p[1]-pos0) for p in pairs if p[1] is not None]) if True else None,
                        softclip=r.query_alignment_start + (len(seq)-r.query_alignment_end) if r.cigarstring else None,
                        cigar=r.cigarstring))
    return out

rows = probe(open_tumor(), "tumor") + probe(open_normal(), "normal")
alt = [r for r in rows if r["base"] == ALT.lower() or r["base"] == ALT.upper()]
other = [r for r in rows if r["base"] not in (None, REF.upper(), REF.lower(), ALT.upper(), ALT.lower())]
print("total rows", len(rows), "alt", len(alt), "other", len(other))
for r in alt:
    print("ALT", r)
# mismatches on the alt reads: count other-base positions along their read
for r in alt:
    pass
# check window error rate in tumor: non-ref bases within +-50bp window
window = {}
for h, nm_ in ((open_tumor(), "tumor"),):
    for r in h.fetch(CHROM, pos0-50, pos0+51):
        if r.is_unmapped or r.is_secondary or r.is_supplementary: continue
        seq = r.query_sequence
        qual = r.query_qualities
        for qpos, rpos in r.get_aligned_pairs(matches_only=True):
            if rpos == pos0: continue
            b = seq[qpos]
            if b.upper() != REF.upper():
                key = (nm_, rpos, b.upper())
                window[key] = window.get(key, 0) + 1
print("window nonref counts:", sorted(window.items(), key=lambda x: -x[1])[:12])