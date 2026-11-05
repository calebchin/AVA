import sys, os, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

chrom, pos = "chr20", 57627348  # 1-based
res = {}

for name, fh in (("tumor", open_tumor()), ("normal", open_normal())):
    pileup = {}
    for p in fh.pileup(chrom, pos - 1, pos, truncate=True, stepper="nofilter", min_base_quality=0):
        pileup[p.reference_pos] = p
    col = pileup.get(pos)
    out = {"ref_header_sq": [sq["SN"] for sq in fh.header.to_dict().get("SQ", [])][:1]}
    if col is not None:
        ref, fwd, rev, oth, bqs, mapqs = {}, {}, {}, {}, {}, {}
        for r in col.pileups:
            if r.is_del or r.is_refskip:
                continue
            b = r.alignment.query_sequence[r.query_position] if r.query_position is not None else None
            q = r.alignment.query_qualities[r.query_position] if r.query_position is not None else 0
            strand = "+" if not r.alignment.is_reverse else "-"
            ref[b if b else "?" if False else b] = ref.get(b, 0)
            if b == "A":
                d = fwd if strand == "+" else rev
                d[ref] = d.get(ref, 0) + 1
                bqs.append(int(q)); mapqs.append(int(r.alignment.mapping_quality))
        # simpler: recompute base counts by strand and base
        counts = {}
        baseQ_by_base = {}
        for r in col.pileups:
            if r.is_del or r.is_refskip:
                continue
            b = r.alignment.query_sequence[r.query_position] if r.query_position is not None else None
            if b is None:
                continue
            strand = "+" if not r.alignment.is_reverse else "-"
            key = (b, strand)
            counts[key] = counts.get(key, 0) + 1
            baseQ_by_base.setdefault(b, []).append(int(r.alignment.query_qualities[r.query_position]))
        out.update({
            "base_counts_by_strand": {f"{b}|{s}": c for (b, s), c in sorted(counts.items())},
            "baseQ_by_base_mean": {b: round(sum(v) / len(v), 1) for b, v in baseQ_by_base.items()},
        })
    res[name] = out

# read-position dependence among tumor A reads: distribution over read cycle
tumor_res = res["tumor"]
print(json.dumps(res, indent=2))