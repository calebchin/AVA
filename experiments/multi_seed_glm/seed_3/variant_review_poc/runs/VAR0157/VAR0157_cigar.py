"""VAR0157 pass 3: CIGAR and base-by-base comparison of alt reads vs local reference."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor

CHROM, IDX0 = "chr15", 50509430 - 1
ALT_QNAMES = {
    "K00139:315:HKKFGBBXX:1:1209:28983:38446",
    "K00139:315:HKKFGBBXX:7:2217:30039:4235",
    "K00139:315:HKKFGBBXX:3:1117:15392:4850",
}
t = open_tumor()

# local reference consensus (high-quality, NM=0 reads only)
loci = range(50509410 - 1, 50509475)
c = {p: {} for p in loci}
for r in t.fetch(CHROM, IDX0 - 200, IDX0 + 200):
    if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_reverse:
        continue  # use forward reads only for a clean consensus
    nmr = r.get_tag("NM") if r.has_tag("NM") else 0
    if nmr != 0:
        continue
    for qpos, rpos in r.get_aligned_pairs(matches_only=True):
        if rpos in c:
            c[rpos][r.query_sequence[qpos]] = c[rpos].get(r.query_sequence[qpos], 0) + 1
ref = {p: (sorted(v.items(), key=lambda x: -x[1])[0][0] if v else None) for p, v in c.items()}
lo, hi = 50509410, 50509449
refseq = "".join(ref[p] for p in (p - 1 for p in range(lo, hi + 1)))
print("forward-NM0 consensus 50509410-50509449:")
print(refseq)

for r in t.fetch(CHROM, IDX0 - 200, IDX0 + 200):
    if r.query_name in ALT_QNAMES and not r.is_secondary and not r.is_supplementary:
        print("\n==", r.query_name, "cigar:", r.cigarstring, "start:", r.reference_start, "end:", r.reference_end, "strand:", "-" if r.is_reverse else "+")
        # alignment pairs including indels, limited to window
        print("  ref-pos: base/ref (query index in stored orientation)")
        for qpos, rpos in r.get_aligned_pairs():
            if rpos is None or rpos is not None and (rpos < 50509420 or rpos > 50509445):
                # include insertion events anchored in window
                continue
            b = r.query_sequence[qpos] if qpos is not None else "(del)"
            mark = "" if qpos is None else ("  <<< VARIANT" if rpos == IDX0 else "")
            print(f"   {rpos+1} {b} vs {ref[rpos] if ref.get(rpos) else '-'}{mark}")