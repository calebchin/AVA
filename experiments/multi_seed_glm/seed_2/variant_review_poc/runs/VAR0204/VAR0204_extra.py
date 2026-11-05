import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

POS = 133812997  # 1-based; 0-based = 133812996
z = POS - 1

def per_read_mismatches(bam):
    out = []
    for r in bam.fetch("chr3", z - 60, z + 60):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        ref = r.get_reference_sequence()
        pairs = r.get_aligned_pairs(matches_only=True)
        mism = []
        for qpos, rpos in pairs:
            if rpos is None or qpos is None:
                continue
            if seq[qpos] is None or ref[rpos] is None:
                continue
            if seq[qpos].upper() != ref[rpos].upper():
                mism.append((rpos, rpos + 1, ref[rpos].upper(), seq[qpos].upper(),
                             int(qual[qpos]) if qual else None, qpos))
        start = r.reference_start
        end_dist = min(POS - start - 1, r.reference_end - 1 - z) if r.reference_end else None
        # end_dist as distance from read end nearest
        lead = POS - start - 1
        trail = (r.reference_end - 1 - z) if r.reference_end else None
        ed = min(lead, trail)
        out.append({
            "name": r.query_name[:18],
            "flag": r.flag,
            "mq": r.mapping_quality,
            "span": (start + 1, r.reference_end if r.reference_end else None),
            "end_dist": ed,
            "base": seq[r.query_positions[...] if False else None],
            "n_mismatch": len(mism),
            "mismatches": mism,
        })
    return out

# Simpler: just report mismatches per read, and count reads whose base at POS is G
def survey(bam, tag):
    recs = []
    for r in bam.fetch("chr3", z, z + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        if r.mapping_quality == 0:
            continue
        # locate query pos for site within aligned pairs
        qp = None
        for qpos, rpos in r.get_aligned_pairs(matches_only=True):
            if rpos == z:
                qp = qpos
                break
        if qp is None:
            continue
        b = r.query_sequence[qp].upper()
        bq = int(r.query_qualities[qp]) if r.query_qualities else None
        lead = z - r.reference_start
        trail = (r.reference_end - 1 - z) if r.reference_end else None
        # mismatches excluding the site itself
        others = []
        for qpos, rpos in r.get_aligned_pairs(matches_only=True):
            if qpos == qp or rpos is None or qpos is None:
                continue
            try:
                rb = r.get_reference_sequence()[rpos].upper()
                qb = r.query_sequence[qpos].upper()
            except Exception:
                continue
            if rb != qb:
                others.append((rpos + 1, rb + ">" + qb, int(r.query_qualities[qpos]) if r.query_qualities else None, rpos - z))
        # indels near site (within 5 bp)
        indel_near = any(c[1] in (1, 2) and c[0] is not None for c in r.cigartuples or []) and \
            any(abs((r.get_aligned_pairs() or [[None, None]])[0][1] or 0) for _ in [])
        recs.append({"base": b, "bq": bq, "mq": r.mapping_quality, "strand": "-" if r.is_reverse else "+",
                     "lead": lead, "trail": trail,
                     "other_mism": others,
                     "nm": r.get_tag("NM") if r.has_tag("NM") else None})
    print(f"=== {tag}: {len(recs)} primary reads ===")
    alt = [x for x in recs if x["base"] == "G"]
    print(f"site base counts: {collections.Counter(x['base'] for x in recs)}")
    print(f"alt(G) reads: {len(alt)}")
    for x in alt:
        print(json.dumps(x))
    # mismatch burden context on ref reads within +-7bp window
    ctx = collections.Counter()
    for x in recs:
        if x["base"] == "G":
            continue
        for m in x["other_mism"]:
            if abs(m[3]) <= 7:
                ctx[(m[1], m[3])] += 1
    print("ref-read other mismatches within +-7bp of site:", dict(ctx))
    print()

with open_tumor() as tb:
    survey(tb, "TUMOR")
with open_normal() as nb:
    survey(nb, "NORMAL")