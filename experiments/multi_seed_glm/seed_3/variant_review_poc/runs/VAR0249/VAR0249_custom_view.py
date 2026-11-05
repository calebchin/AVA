"""Custom read-level view for VAR0249 chr9:131328480 A>G.
Adds: raw alt-read detail (cigar, full read length, offset within read, mate info),
context base composition in a +/-10bp window (neighbor-mismatch / local error check),
and overlap-extended pileup stats.
"""
import sys, os, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS, REF, ALT = "chr9", 131328480, "A", "G"
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0249/custom_view.json"

res = {}
for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    reads = list(bam.fetch(CHROM, POS - 1, POS))
    detail = []
    for r in reads:
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        # offset of POS within the read's aligned span (0-based)
        ref_end = r.reference_end  # 0-based exclusive
        ref_start = r.reference_start
        off = (POS - 1) - ref_start
        from_end = ref_end - 1 - (POS - 1)
        cig = r.cigarstring if len(r.cigarstring) < 60 else ">60"
        # base call at POS
        qpos = r.get_reference_positions(full_length=True)
        idx = qpos.index(POS - 1) if (POS - 1) in qpos else None
        base = r.query_sequence[idx] if idx is not None and r.query_sequence else None
        bq = r.query_qualities[idx] if idx is not None and r.query_qualities is not None else None
        detail.append(dict(
            qname=r.query_name, strand="-" if r.is_reverse else "+",
            mapq=r.mapping_quality, base=base, bq=bq,
            off_start=off, off_end=from_end, readlen=r.query_length,
            cigar=cig, nm=r.get_tag("NM") if r.has_tag("NM") else None,
            start=ref_start, end=ref_end, prop=r.is_proper_pair,
            mateDist=(abs(r.template_length) if r.template_length else None),
        ))
    # window composition around the locus (indel / clustering context)
    winstats = []
    for p in bam.pileup(CHROM, POS - 6, POS + 5, truncate=False, stepper="nofilter"):
        if not (POS - 6 <= p.reference_pos < POS + 5):
            continue
        bases = {}
        for pr in p.pileups:
            if pr.is_del or pr.is_refskip:
                b = "*" if pr.is_del else "#"
            else:
                b = pr.alignment.query_sequence[pr.query_position] if pr.query_position is not None else "?"
            bases[b] = bases.get(b, 0) + 1
        winstats.append(dict(pos=p.reference_pos + 1, **bases))
    res[name] = dict(n_alt_reads=len([d for d in detail if d["base"] == ALT]),
                     detail=detail, window=winstats)
    bam.close()

with open(OUT, "w") as f:
    json.dump(res, f, indent=1)

# console summary
for name, d in res.items():
    print("==", name, "==")
    for k in d["detail"]:
        if k["base"] in (ALT, "N"):
            print("ALT-read:", k)
    print("window:", json.dumps(d["window"], separators=(",", ":")))