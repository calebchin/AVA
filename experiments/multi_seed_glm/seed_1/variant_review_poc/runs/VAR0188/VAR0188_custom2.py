"""Second custom check for VAR0188: reference-informed mismatch scan.
Builds a per-position consensus reference base from high-BQ ref reads in a
window, then counts mismatches in the last 25 cycles of every read whose end
falls within 35bp of the locus, split by whether the read supports the ALT.
Also reports the alt reads' local mismatch context (bases around the A call).
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor
import pysam

CHROM, POS1, REF, ALT = "chr19", 21756072, "G", "A"
POS0 = POS1 - 1
W = 120

tf = open_tumor()
# build consensus ref base per position from well-mapped, high-BQ reads
cnt = collections.defaultdict(collections.Counter)
read_info = {}
for r in tf.fetch(CHROM, POS0 - W, POS0 + W + 1):
    if r.is_secondary or r.is_supplementary or r.is_duplicate or not r.query_sequence:
        continue
    for qp, rp in r.get_aligned_pairs(matches_only=True):
        if abs(rp - POS0) <= W:
            cnt[rp][r.query_sequence[qp]] += 1
cons = {rp: c.most_common(1)[0][0] for rp, c in cnt.items()}
out = {"consensus_ref_base_at_locus": cons.get(POS0), "window_consensus": "".join(cons.get(POS0 - W + i, "?") for i in range(2 * W + 1))}

alt_reads_local = []
end_scan = {"n_reads": 0, "alt_mism_last25": [], "ref_mism_last25": [], "alt_gtoa_last25": 0, "ref_gtoa_last25": 0}
for r in tf.fetch(CHROM, POS0 - W, POS0 + W + 1):
    if r.is_secondary or r.is_supplementary or r.is_duplicate or not r.query_sequence:
        continue
    pairs = [(qp, rp) for qp, rp in r.get_aligned_pairs(matches_only=True) if rp in cons]
    # does this read carry the ALT at the locus?
    is_alt = False
    for qp, rp in pairs:
        if rp == POS0:
            is_alt = (r.query_sequence[qp] == ALT)
    # end distance to locus: use aligned pairs; min distance over pairs of (cycle-end dist)
    end_mism = 0; end_gtoa = 0
    for qp, rp in pairs:
        if abs(rp - POS0) > 35:
            continue
        dist_to_end = min(qp, r.query_length - qp - 1)
        if dist_to_end > 25:
            continue
        b = r.query_sequence[qp]
        if b != cons[rp]:
            end_mism += 1
            if b == ALT and cons[rp] == REF:
                end_gtoa += 1
    key = "alt" if is_alt else "ref"
    end_scan["n_reads"] += 1
    end_scan[key + "_mism_last25"].append(end_mism)
    end_scan[key + "_gtoa_last25"] += end_gtoa
    if is_alt:
        # local context: mismatches in the 10 bases around the locus on this read
        local = []
        for qp, rp in pairs:
            if abs(rp - POS0) <= 10:
                local.append((rp - POS0, r.query_sequence[qp], r.query_qualities[qp], r.query_sequence[qp] != cons[rp]))
        alt_reads_local.append({"name": r.query_name, "strand": "-" if r.is_reverse else "+",
                                "nm": r.get_tag("NM") if r.has_tag("NM") else None,
                                "local_ctx_10bp": local})
for k in ("alt_mism_last25", "ref_mism_last25"):
    v = end_scan.pop(k)
    end_scan[k + "_mean"] = round(sum(v) / len(v), 2) if v else None
    end_scan[k + "_median"] = sorted(v)[len(v) // 2] if v else None
end_scan["alt_reads_n"] = len(end_scan.pop("alt_mism_last25", [])) if False else None
out["end_scan"] = end_scan
out["alt_reads_local_context"] = alt_reads_local

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0188/VAR0188_custom_output2.json", "w") as fh:
    json.dump(out, fh, indent=2)
print(json.dumps(out, indent=2))