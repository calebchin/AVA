import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr9", 88422638, "C", "A"

def fetch(chrom, start, end):
    bam = open_tumor()
    return list(bam.fetch(chrom, start, end)), bam

out = {"tumor_reads": []}
bam = open_tumor()
for r in bam.fetch(CHROM, POS - 1, POS):
    if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped:
        continue
    if r.mapping_quality < 1:
        continue
    # find read base at POS
    seq = r.query_sequence
    qual = r.query_qualities
    pos0 = POS - 1
    rp = r.get_reference_positions()
    idx = None
    for i, p in enumerate(rp):
        if p == pos0:
            idx = i
            break
    if idx is None:
        continue
    base = seq[idx].upper()
    rec = {
        "align_pos": int(rp[0]), "cigar": r.cigarstring,
        "strand": "-" if r.is_reverse else "+",
        "read1": r.is_read1, "read2": r.is_read2,
        "base": base, "bq": int(qual[idx]),
        "mapq": r.mapping_quality,
        "len": r.query_length,
        "dist_to_end": int(min(idx, len(seq) - 1 - idx)),
        "nm": r.get_tag("NM") if r.has_tag("NM") else None,
        "mate_pos": r.next_reference_start,
        "flag": r.flag,
    }
    # per-read counts of C>A (and C>T damage pattern) mismatches across whole read
    ca = ct = 0
    for i, p in enumerate(rp):
        b = seq[i].upper()
        q = int(qual[i])
        if b != "C" or q < 20:
            continue
        refb = "A"  # unknown without ref; use md tag instead
    try:
        md = r.get_tag("MD") if r.has_tag("MD") else None
    except KeyError:
        md = None
    rec["md"] = md
    out["tumor_reads"].append(rec)

# summarize alt (C>A) reads and ref-read C>A-like mismatches from MD
alts = [r for r in out["tumor_reads"] if r["base"] == ALT]
refs = [r for r in out["tumor_reads"] if r["base"] == REF]
def md_ca(md):
    # count 0-length matches followed by letter X where implied ref is C: approximate with MD tokens
    if not md:
        return {}
    return md

out["alt_reads_full"] = json.loads(json.dumps(alts))
out["r1_r2_of_alt"] = collections.Counter(["R1" if r["read1"] else "R2" for r in alts])
out["r1_r2_of_ref"] = collections.Counter(["R1" if r["read1"] else "R2" for r in refs])
out["strand_of_alt"] = collections.Counter(r["strand"] for r in alts)
out["alt_md"] = [r["md"] for r in alts]
# reference-direction context: is a read1-reverse pair = forward-strand DNA molecule read?
# F1R2 vs F2R1 style classification
def orient(r):
    # read orientation relative to reference: F = aligns forward
    astrand = "+" if r["strand"] == "+" else "-"
    first = r["read1"]
    if astrand == "+" and first: return "F1R2_like(+R1)"
    if astrand == "+" and not first: return "F2R1_like(+R2)"
    if astrand == "-" and first: return "F1R2_like(-R1)"
    return "F2R1_like(-R2)"
out["orient_alt"] = collections.Counter(orient(r) for r in alts)
out["orient_ref"] = collections.Counter(orient(r) for r in refs)

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0035/custom_features.json", "w") as f:
    json.dump(out, f, indent=2, default=str)
print(json.dumps({k: out[k] for k in ["r1_r2_of_alt", "r1_r2_of_ref", "orient_alt", "orient_ref", "alt_md"]}, indent=2, default=str))
for r in alts:
    print(r)