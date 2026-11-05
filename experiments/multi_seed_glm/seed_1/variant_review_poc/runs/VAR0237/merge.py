#!/usr/bin/env python
"""Merge custom probe results into evidence.json for VAR0237."""
import json

BASE = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0237"
ev = json.load(open(f"{BASE}/evidence.json"))
p1 = json.load(open(f"{BASE}/probe_out.json"))
p2 = json.load(open(f"{BASE}/probe2_out.json"))
p4 = json.load(open(f"{BASE}/probe4_out.json"))
p5 = json.load(open(f"{BASE}/probe5_out.json"))
p6 = json.load(open(f"{BASE}/probe6_out.json"))

ev["custom_probes"] = dict(
    provenance=("Features derived by VAR0237_extractor.py copies + probe1-6 scripts in this run "
                "folder (modified copies of the shared extractor; shared script unmodified)."),
    probe1_neighborhood=dict(
        local_11bp_window_counts_0_to_3=dict(
            minus3="T:45", minus2="G:45", minus1="G:45",
            pos0="T:6, G:37", pos1="A:14, G:29", pos2="T:43", pos3="T:40"),
        normal_pos_counts=dict(minus3="T:41", minus2="G:40", minus1="G:40", pos0="G:38",
                               pos1="A:11, G:28", pos2="T:38", pos3="T:39")),
    probe2_mismatch_haplotype=dict(
        method="per-read mismatches vs local majority consensus within +/-130bp, tumor",
        alt_reads_mm_offsets=dict(neg82=5, neg35=3, plus1=6),
        ref_reads_mm_offsets=dict(neg65=1, neg59=4, plus1=8,
                                  scattered=[16, 27, 31]),
        alt_n=6, ref_n=38,
        alt_all_have_nm_ge3=True,
        ref_nm_median=0, ref_nm_mean=0.421,
        alt_nm_hist={"3": 4, "4": 2}),
    probe4_haplotype_crosstab=dict(
        tumor=dict(
            base_at_29359263_minus82=dict(G=8, T=5),
            base_at_29359346_plus1=dict(G=29, A=14),
            base_at_29359310_minus35=dict(T=32, A=3),
            reads_with_T_at_minus82=dict(n=5, all_6_have_b0_T=True, mapqs=[0, 9, 25, 37, 40]),
            all_6_alt_reads=dict(hap1_A=6, hap82_T=5, hap35_A=3,
                                 cigar="no indels; all full-length matches",
                                 nm_accounted_by_cosereg_mismatches=True)),
        normal=dict(
            base_at_29359263_minus82=dict(G=13, T=0),
            base_at_29359346_plus1=dict(G=28, A=11),
            base_at_29359310_minus35=dict(T=31, A=0),
            reads_at_locus=40, alt_reads=0)),
    probe5_nmq_crosstab=dict(
        tumor=dict(
            reads_b1_G=dict(n=29, nm_median=0, nm_mean=0.14, mapq_median=60,
                            strand="19R/10F", b0=dict(G=29)),
            reads_b1_A=dict(n=14, nm_median=2, nm_mean=2.29, mapq_median=25,
                            strand="14R/0F", b0=dict(T=6, G=8))),
        normal=dict(
            reads_b1_G=dict(n=28, nm_median=0, nm_mean=0.11, mapq_median=48,
                            strand="15R/13F", b0=dict(G=28)),
            reads_b1_A=dict(n=11, nm_median=2, nm_mean=1.73, mapq_median=40,
                            strand="9R/2F", b0=dict(G=11)))),
    probe6_xa_and_mates=dict(
        alt_reads_with_XA_alternate_placements=3,
        xa_examples=[
            "chrUn_KI270442v1,-281341,149M,3;chr20,-29796827,149M,3;chr22,11315595,149M,6",
            "chrUn_KI270442v1,-281369,117M,2;chr20,-29796855,117M,2;chr22,11565000,117M,5",
            "chr20,-29796864,121M,2;chrUn_KI270442v1,-121M,2;chr22,11564987,121M,4"],
        interpretation=("XA tags show near-identical paralogous copies (chr20:~29.80Mb, "
                        "chrUn_KI270442v1, chr22:~11.3-11.6Mb) at 2-3 mismatches; locus is in a "
                        "duplicated/repetitive context, divergent reads map ambiguously."),
        alt_mates=dict(all_proper_pair=True, mate_mapqs=[25, 40, 37, 0, 9, 0],
                       tlens=[-313, -362, -334, -533, -343, -334])),
)

json.dump(ev, open(f"{BASE}/evidence.json", "w"), indent=2)
print("evidence.json updated with custom_probes section")