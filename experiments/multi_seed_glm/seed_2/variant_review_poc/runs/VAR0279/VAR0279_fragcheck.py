"""Small check for VAR0279: alt-read fragment identity + site-wide end-distance context."""
import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

POS0 = 115906967
out = {"alt_reads_fragment_info": {}, "site_end_dist_hist": {}}

for name, handle in (("tumor", open_tumor()), ("normal", open_normal())):
    frags = []
    enddists = []
    for read in handle.fetch("chr12", POS0, POS0 + 1):
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
            continue
        if read.reference_start <= POS0 < read.reference_end:
            enddists.append([POS0 - read.reference_start, read.reference_end - 1 - POS0])
            base = read.query_sequence[POS0 - read.reference_start]
            if base == "G":
                frags.append({"qname": read.query_name, "strand": "-" if read.is_reverse else "+",
                              "start1": read.reference_start + 1,
                              "mate_start": None if read.next_reference_start < 0 else read.next_reference_start + 1,
                              "pair_flag": read.is_proper_pair,
                              "tlen": read.template_length})
    out["alt_reads_fragment_info"][name] = frags
    left = sorted(d[0] for d in enddists)
    out["site_end_dist_hist"][name] = {"min_left": left[0] if left else None,
                                       "median_left": left[len(left)//2] if left else None,
                                       "n": len(left),
                                       "frac_left_le_14": sum(1 for x in left if x <= 14) / len(left) if left else None}

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0279/extra_fragment_info.json", "w") as f:
    json.dump(out, f, indent=2)
print(json.dumps(out, indent=2))