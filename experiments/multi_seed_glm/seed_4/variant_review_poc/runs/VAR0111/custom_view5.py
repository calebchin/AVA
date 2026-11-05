"""Round 5: quantified start-family enrichment + merge derived features into evidence.json"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam
pysam.set_verbosity(0)

CHROM, POS = "chr1", 28190250
P0 = POS - 1

def base_at_site(read):
    for (qp, rp) in read.get_aligned_pairs(matches_only=True):
        if rp == P0:
            return read.query_sequence[qp]
    return None

def stats(sample):
    bf = open_tumor() if sample == "tumor" else open_normal()
    ref_off, alt_off, ref_start_ge231, ref_tot = [], [], 0, 0
    for r in bf.fetch(CHROM, P0 - 200, P0 + 200):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate: continue
        if not (r.reference_start <= P0 < r.reference_end): continue
        off = P0 - r.reference_start
        if base_at_site(r) == "A":
            alt_off.append(off)
        elif base_at_site(r) == "G":
            ref_off.append(off); ref_tot += 1
            if r.reference_start >= 28190231:
                ref_start_ge231 += 1
    import math
    frac = ref_start_ge231 / ref_tot
    p = frac ** len(alt_off)
    print(f"{sample}: ref_n={ref_tot} ref_start>=231: {ref_start_ge231} ({frac:.3f}) alt_n={len(alt_off)} alt_offsets={sorted(alt_off)} p_all_alt_in_family={p:.2e}")
    bf.close()
    return frac, p, len(alt_off)

derived = {"start_family": {"family_start_0based": 28190231, "site_off5p_range": [15, 18]}}
out = {}
for s in ("tumor", "normal"):
    f, p, n = stats(s)
    out[s] = {"alt_reads": n, "p_all_alt_start_ge_28190231_under_ref_start_dist": p}

# write merged evidence
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0111/evidence.json") as fh:
    ev = json.load(fh)
ev["custom_derived"] = {
    "start_family_enrichment": {
        "note": "all alt reads (both samples) have alignment left edge at 0-based chr1:28190231-28190234, site 15-18bp from left edge; for reverse-strand alt reads this equals 15-18bp from the sequencing 3' end",
        "tumor": out["tumor"],
        "normal": out["normal"],
    },
    "tumor_alt_fragments": [
        {"fragment": "K00139:315:HKKFGBBXX:1:1202:19219:29480", "mate": "R2", "strand": "R", "refL": 56, "tlen": -428, "off5p": 18, "altBQ": 22, "NM": 1},
        {"fragment": "K00139:315:HKKFGBBXX:3:2209:30790:22870", "mate": "R2", "strand": "R", "refL": 59, "tlen": -483, "off5p": 18, "altBQ": 37, "NM": 1},
        {"fragment": "K00139:315:HKKFGBBXX:1:2212:27755:42859", "mate": "R2", "strand": "R", "refL": 75, "tlen": -379, "off5p": 16, "altBQ": 22, "NM": 1},
        {"fragment": "K00139:315:HKKFGBBXX:3:2108:16844:45408", "mate": "R2", "strand": "R", "refL": 50, "tlen": -354, "off5p": 15, "altBQ": 32, "NM": 1},
        {"fragment": "K00139:315:HKKFGBBXX:3:1208:20782:19248", "mate": "R2", "strand": "F", "refL": 47, "tlen": 106, "off5p": 16, "altBQ": 42, "NM": 1, "clip3": 6,
         "discordant_fragment": True,
         "discordance": "overlapping mate of same fragment spans site with G, BQ=42, NM=0 (contradicts A on the other mate; a single molecule cannot carry both alleles -> at least one mate is a sequencing error at this exact site)"}
    ],
    "normal_alt_fragments": [
        {"fragment": "K00139:316:HKKGKBBXX:1:2112:22030:19442", "mate": "R1", "strand": "R", "refL": 62, "tlen": -403, "off5p": 18, "altBQ": 11, "NM": 2, "other_mismatch_rel_site": -8},
        {"fragment": "K00139:316:HKKGKBBXX:3:1212:30638:33541", "mate": "R2", "strand": "F", "refL": 52, "tlen": 137, "off5p": 18, "altBQ": 42, "NM": 1, "clip5": 5}
    ],
    "reference_context_pm12bp": "GGGATTACAGGC [G] TGAGCCACCATG  (not a CpG on the forward strand)",
    "local_noise_floor_pm60bp": "no other position with >=3 non-consensus reads in either sample; site carries 5 alt (tumor) and 2 alt (normal)",
    "notes": "custom_view*.py: copies/derivations of the shared extractor logic run on bam_access handles (same reads, no filters changed; flagged reads excluded as in the base extractor)"
}
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0111/evidence.json", "w") as fh:
    json.dump(ev, fh, indent=2)
print("evidence.json updated with custom_derived")