import sys, statistics, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

POS = 61025278  # 1-based
CHROM = "chr7"

def stats_for(sample_name, fh):
    ref_sc, ref_mq, alt_mq = [], [], []
    for r in fh.fetch(CHROM, POS - 1, POS):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        if not (r.reference_start <= POS - 1 < r.reference_end or 0):
            continue
        if r.reference_start > POS - 1 or (r.reference_end is not None and POS - 1 >= r.reference_end):
            continue
        bases = r.query_sequence
        quals = r.query_qualities
        qpos = r.get_query_positions() if False else None
        # find query offset for POS
        off = POS - 1 - r.reference_start
        if off < 0 or off >= len(bases):
            continue
        base = bases[off]
        sc = r.cigarstring
        # leading softclip length
        import re
        m = re.match(r"^(\d+)S", sc or "")
        lead = int(m.group(1)) if m else 0
        m2 = re.search(r"(\d+)S$", sc or "")
        trail = int(m2.group(1)) if m2 else 0
        total_sc_len = sum(int(n) for n, op in re.findall(r"(\d+)([MIDNSHP=X])", sc or "") if op == "S")
        if base == "A":
            alt_mq.append(r.mapping_quality)
        elif base == "G":
            ref_mq.append(r.mapping_quality)
            ref_sc.append((lead, trail, total_sc_len, r.mapping_quality))
    ref_sc_lens = [t[2] for t in ref_sc]
    ref_lead = [t[0] for t in ref_sc]
    clipped = sum(1 for l in ref_sc_lens if l > 0)
    lead_clipped = sum(1 for l in ref_lead if l > 0)
    out = {
        "sample": sample_name,
        "ref_n": len(ref_sc),
        "ref_sc_any": clipped,
        "ref_sc_any_frac": round(clipped / max(1, len(ref_sc)), 3),
        "ref_leading_clip_frac": round(lead_clipped / max(1, len(ref_sc)), 3),
        "ref_sc_median": float(statistics.median(ref_sc_lens)) if ref_sc_lens else None,
        "ref_mq_median": float(statistics.median(ref_mq)) if ref_mq else None,
        "ref_mq_lt20": sum(1 for m in ref_mq if m < 20),
        "alt_n": len(alt_mq),
        "alt_mq_median": float(statistics.median(alt_mq)) if alt_mq else None,
        "alt_mq_lt20": sum(1 for m in alt_mq if m < 20),
    }
    return out

tf = open_tumor(); nf = open_normal()
res = [stats_for("tumor", tf), stats_for("normal", nf)]
print(json.dumps(res, indent=1))
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0336/ref_context.json", "w") as f:
    json.dump(res, f, indent=1)