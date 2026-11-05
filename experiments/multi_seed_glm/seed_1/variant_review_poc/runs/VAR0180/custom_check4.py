import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr22", 48775459
POS0 = POS1 - 1
bt = bam_access.open_tumor()


def md_mismatch_positions(r):
    md = r.get_tag("MD") if r.has_tag("MD") else None
    out = []
    if not md:
        return out
    refpos = r.reference_start
    i = 0
    while i < len(md):
        c = md[i]
        if c.isdigit():
            j = i
            while j < len(md) and md[j].isdigit():
                j += 1
            refpos += int(md[i:j]); i = j
        elif c == "^":
            j = i + 1
            while j < len(md) and md[j].isalpha():
                j += 1
            refpos += (j - i - 1); i = j
        else:
            out.append(refpos + 1)
            i += 1
    return out


def base_at_site(r):
    for qp, rp in r.get_aligned_pairs():
        if rp == POS0 and qp is not None:
            return r.query_sequence[qp], r.query_qualities[qp]
    return None, None


groups = {}
for r in bt.fetch(CHROM, POS0 - 1, POS1):
    if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
        continue
    if r.mapping_quality < 20:
        continue
    b, q = base_at_site(r)
    if b is None:
        continue
    n = r.get_tag("NM") if r.has_tag("NM") else 0
    grp = f"base={b} NM{'10+' if n >= 10 else '<10'}"
    g = groups.setdefault(grp, {"n": 0, "md_mm_at_48775459": 0, "starts": []})
    g["n"] += 1
    mm = md_mismatch_positions(r)
    if POS1 in mm:
        g["md_mm_at_48775459"] += 1
    g["starts"].append(r.reference_start + 1)

print(json.dumps({k: {"n": v["n"], "has_site_in_MD_mm": v["md_mm_at_48775459"],
                      "n_distinct_starts": len(set(v["starts"])[0:0]) if False else len(set(v["starts"]))}
                  for k, v in groups.items()}, indent=2))

# For high-NM reads that show REF at the site (G): what do their mismatch signatures look like near the site?
sig = []
for r in bt.fetch(CHROM, POS0 - 1, POS1):
    if r.mapping_quality < 20 or r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
        continue
    b, q = base_at_site(r)
    if b is None or b != "G":
        continue
    n = r.get_tag("NM") if r.has_tag("NM") else 0
    if n >= 10:
        mm = md_mismatch_positions(r)
        sig.append({
            "start": r.reference_start + 1, "strand": "-" if r.is_reverse else "+",
            "nm": n, "bq_site": q, "mm_positions_1k": sorted(p for p in mm),
        })
print(json.dumps(sig[:5], indent=2)[:2500])
print("n high-NM ref reads:", len(sig))