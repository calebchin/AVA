#!/usr/bin/env python3
# VAR0047: merge derived features into evidence.json (extractor output preserved).
import json, collections, sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr8", 70554019
POS0 = POS - 1
bn = bam_access.open_normal()
bt = bam_access.open_tumor()

ev = json.load(open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0047/evidence.json"))

cons = collections.defaultdict(collections.Counter)
for r in bn.fetch(CHROM, POS0 - 30, POS + 30):
    if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
        continue
    for p, b in zip(r.get_reference_positions(), r.query_sequence):
        if p is not None and POS0 - 30 <= p < POS + 30:
            cons[p][b] += 1
refseq = {p: c.most_common(1)[0][0] for p, c in cons.items()}

alts = []
ref_mm_read = []
for r in bt.fetch(CHROM, POS0 - 30, POS + 30):
    if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
        continue
    rp = r.get_reference_positions()
    if POS0 not in rp:
        continue
    mism = [(p + 1, r.query_sequence[i]) for i, p in enumerate(rp)
            if p is not None and p in refseq and r.query_sequence[i] != refseq[p]]
    rec = dict(mism=mism, isalt=r.query_sequence[rp.index(POS0)] == "T",
               read2fwd=r.is_read2 and not r.is_reverse)
    if rec["isalt"]:
        alts.append(rec)
    else:
        ref_mm_read.append(rec)

gt17 = sum(1 for a in alts if (70554017, "T") in a["mism"])
ct18 = sum(1 for a in alts if (70554018, "T") in a["mism"])
mm17 = sum(1 for x in ref_mm_read if any(p == 70554017 for p, _ in x["mism"]))
mm18 = sum(1 for x in ref_mm_read if any(p == 70554018 for p, _ in x["mism"]))
mm19ref = sum(1 for x in ref_mm_read if any(p == 70554019 for p, _ in x["mism"]))
ref_read2fwd = sum(1 for x in ref_mm_read if x["read2fwd"])

derived = {
    "alt_reads_all_read2_forward_flag163": {"n_alt": len(alts), "all_read2_fwd": all(a["read2fwd"] for a in alts)},
    "ref_read2_forward_fraction_tumor": {"n": len(ref_mm_read), "count": ref_read2fwd,
                                         "frac": ref_read2fwd / len(ref_mm_read),
                                         "p_all5_alt_in_this_class": 0.366 ** 5},
    "neighbor_mismatch_cluster_alt_vs_norm_consensus": {
        "G_T_at_70554017": {"alt_reads_with": gt17, "of": len(alts), "ref_reads_with": mm17},
        "C_T_at_70554018": {"alt_reads_with": ct18, "of": len(alts), "ref_reads_with": mm18},
        "A_T_at_70554019_ref_reads_with": mm19ref,
        "T_homopolymer_downstream_70554020_70554024": True},
    "ref_read_mismatch_rate_vs_normcons": {"mean_per_read": round(sum(len(x['mism']) for x in ref_mm_read) / len(ref_mm_read), 3),
                                           "reads_with_any_mismatch": sum(1 for x in ref_mm_read if x["mism"]), "n": len(ref_mm_read)},
    "alt_reads_total_mismatch_rate_vs_normcons": round(sum(len(a['mism']) for a in alts) / len(alts), 3),
    "alt_mates_overlap_locus": False,
    "mods_made": "probe scripts in runs/VAR0047 only; evidence.json = extractor output + derived_features block (no other changes)"
}
ev["derived_features"] = derived
json.dump(ev, open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0047/evidence.json", "w"), indent=2)
print(json.dumps(derived, indent=2)[:1500])