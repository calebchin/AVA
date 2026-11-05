import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr22", 48775459
POS0 = POS1 - 1
bt = bam_access.open_tumor()

# check reference-sequence access
try:
    print("get_reference_sequence:", repr(bt.get_reference_sequence(CHROM, POS0, POS0 + 1)))
except Exception as e:
    print("get_reference_sequence failed:", e)

# header contig lengths (sanity that chr22:48775459 is in range)
hdr = bt.header.to_dict()
print("chr22 len:", hdr.get("SQ", []))
sq = [s for s in hdr.get("SQ", []) if s.get("SN") == "chr22"]
print("chr22:", sq)

# high-NM reads: where are their mismatches? Use MD tag instead of ref sequence
from collections import Counter
posc = Counter()
readinfo = []
for r in bt.fetch(CHROM, POS0 - 300, POS0 + 300):
    if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
        continue
    n = r.get_tag("NM") if r.has_tag("NM") else 0
    md = r.get_tag("MD") if r.has_tag("MD") else None
    # parse MD: mismatches are letters, indels prefixed by ^/\d+
    mdmm = []
    if md:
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
                mdmm.append(refpos + 1)  # 1-based mismatch pos
                i += 1
    if n >= 10:
        readinfo.append({
            "start": r.reference_start + 1,
            "strand": "-" if r.is_reverse else "+",
            "nm": n,
            "overlaps_site": r.reference_start - 1 <= POS0 <= r.reference_end - 1,
            "n_md_mm_total": len(mdmm),
            "md_mm_positions": mdmm,
        })
    for p in mdmm:
        posc[p] += 1

print("n_highNM_reads:", len(readinfo))
print("total high-NM read overlaps spanning site:",
      sum(1 for x in readinfo if x["overlaps_site"]))
print("most mismatch-frequent positions (1-based, count):", posc.most_common(15))
# mismatches within 30bp of site
near = [(p, c) for p, c in posc.items() if abs(p - POS1) <= 30]
print("mismatch positions within 30bp of site:", sorted(near))
print(json.dumps(readinfo[:4], indent=2))