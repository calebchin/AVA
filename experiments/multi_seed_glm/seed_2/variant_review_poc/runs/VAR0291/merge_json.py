import json
ev = json.load(open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0291/evidence.json"))
cv = json.load(open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0291/custom_view.json"))

alt = ev["tumor"]["alt_read_table"]
from itertools import combinations
# hypergeometric enrichment of alt reads in the low-BQ tail
lowbq_ref = sum(1 for r in ev["tumor"].get("alt_read_table", []) )  # placeholder; use detail below
detail = cv["detail"]["tumor"]
nbq = len([d for d in detail if d["bq"] <= 20])          # reads with BQ<=20 at locus
nalt_lowbq = len([d for d in cv["alt_reads_detail"] if d["bq"] <= 20])
n_locus = len(ev["tumor"]["alt_read_table"]) + ev["tumor"]["ref_count"]
n_lowbq_ref = nbq - nalt_lowbq
# P(at least observed alt-lowBQ count) via hypergeom
import math
def hyper_tail(n_pop, k_bad, n_draw, x):
    tot = 0
    for i in range(x, min(k_bad, n_draw)+1):
        tot += math.comb(k_bad, i)*math.comb(n_pop-k_bad, n_draw-i)
    return tot/math.comb(n_pop, n_draw)
p_bq = hyper_tail(n_locus, nbq, ev["tumor"]["alt_count"], nalt_lowbq)
# P(0 fwd strand among alt, given balanced ref)
p_strand = sum(math.comb(ev["tumor"]["alt_count"], i) for i in range(0, ev["tumor"]["alt_count"]+1, ev["tumor"]["alt_count"]) if 0 <= i <= 1) \
           if False else sum(math.comb(5, i)*(0.5)**5 for i in (0,5))
locus_neighbors = cv["neighbor"]
max_other = max(v["other"] for k, v in locus_neighbors["tumor"].items() if k != 0)
total_other_off0 = sum(v["other"] for k, v in locus_neighbors["tumor"].items() if k != 0)

ev["derived"] = {
    "custom_bam_access": True,
    "custom_windows": "fetched chr6:(POS-60)-(POS+60) per-read; neighbor consensus scan POS-25..POS+25 (cigar-walk alignment)",
    "alt_reads_all_reverse": all(r["strand"] == "-" for r in cv["alt_reads_detail"]),
    "alt_bq_le20_count": nalt_lowbq,
    "locus_bq_le20_count": nbq,
    "hypergeom_p_alt_lowbq_enrichment": p_bq,
    "p_all_alt_reads_one_strand": p_strand,
    "alt_nm_list": [r["nm"] for r in cv["alt_reads_detail"]],
    "alt_end_dist_list": [[r["dl"], r["dr"]] for r in cv["alt_reads_detail"]],
    "neighbor_max_other_offlocus": max_other,
    "neighbor_total_other_offlocus": total_other_off0,
    "locus_other_offlocus_isolated": total_other_off0 <= 6,
    "normal_neighbor_off0_other_total": sum(v["other"] for k, v in locus_neighbors["normal"].items() if k != 0)
}
json.dump(ev, open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0291/evidence.json","w"), indent=2)
print("p_bq_enrich=%.4f p_strand=%.4f nbq=%d nalt_lowbq=%d off0_other=%d max_off0_other=%d normal_off0_other=%d" %
      (p_bq, p_strand, nbq, nalt_lowbq, total_other_off0, max_other, sum(v["other"] for k, v in locus_neighbors["normal"].items() if k != 0)))
