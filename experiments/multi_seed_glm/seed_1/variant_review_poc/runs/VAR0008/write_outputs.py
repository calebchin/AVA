#!/usr/bin/env python
"""Merge derived views into evidence.json and write adjudication.json for VAR0008."""
import json

EV = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0008/evidence.json"

with open(EV) as fh:
    ev = json.load(fh)

derived = {
    "derived_views_note": "Features below were computed with my modified copies (VAR0008_extractor.py base; "
                          "deep_view.py and targeted_checks.py) inside my run folder using bam_access handles. "
                          "No labels, no callers, no annotations; alignment data only.",
    "extractor_copies_used": ["VAR0008_extractor.py (shared extractor copied unchanged as baseline)",
                              "deep_view.py (added: per-read QNAME/mate/CIGAR/MD-table, MD-mismatch list per alt read, "
                              "+/-30bp window pileup with strand/base breakdown)",
                              "targeted_checks.py (added: qpos-vs-read-end orientation verification, read-length and "
                              "mean-BQ profile of alt vs ref reads, MD-tag mismatch inventory +/-60bp)"],
    "md_mismatch_context_within_60bp (position: [strand, refbase])": {
        "tumor": ["132982198(-,T)", "132982229(-,G)", "132982236(-,C)", "132982237(v)(-A)x3",
                  "132982245(-,A)", "132982247(-,G)", "132982252(-,G)", "132982255(-,A)",
                  "132982259(-,T)", "132982260(-,T)", "132982270(-,A)"],
        "normal": ["132982192(-,G)x3", "132982200(-,C)", "132982211(-,T)", "132982214(-,C)x2",
                   "132982221(-,C)", "132982227(-,C)", "132982229(-,G)", "132982237(v)(-A)x3",
                   "132982241(-,C)", "132982248(-,C)", "132982255(-,A)x2", "132982263(-,T)",
                   "132982266(-,T)", "132982276(+,G)", "132982291(+,A)"]
    },
    "tumor_alt_read_MD_context": [
        {"qname": "K00139:315:HKKFGBBXX:3:1211:19655:10827", "md": "7G7A45",
         "reading": "variant at ref-forward qpos 15/61; extra mismatch at 132982229 (ref G) 15bp away - same recurrent-error position also errors in the NORMAL"},
        {"qname": "K00139:315:HKKFGBBXX:3:1217:16925:14115", "md": "8C0A45",
         "reading": "ADJACENT double mismatch: 132982236(ref C) + 132982237(ref A/variant) at qpos 8-9 both within 9bp of read end; site BQ=11"},
        {"qname": "K00139:315:HKKFGBBXX:3:1225:3821:39343", "md": "0A69",
         "reading": "read starts exactly at the variant; alt base is its first ref-aligned base (qpos 0) = read edge; rest of read perfect"}
    ],
    "normal_alt_read_MD_context": [
        {"md": "8G21C22A19", "reading": "3 mismatches over 73bp incl. one at recurrent-error site 132982192(ref G); site BQ=7"},
        {"md": "5T25A21", "reading": "2 mismatches over 53bp incl. one at 132982211; site BQ=7"},
        {"md": "9A46", "reading": "variant at qpos 9/56 near read end; site BQ=7"}
    ],
    "read_edge_analysis (ref-forward qpos; reverse-strand reads => qpos 0 = final sequenced cycles at ref-left edge)": {
        "tumor_alt_qpos_vs_qlen": [15, 9, 0], "normal_alt_qpos_vs_qlen": [53, 31, 9],
        "both_samples_all_6_alt_obs_within_22bp_of_a_read_end": True,
        "tumor_alt_at_exact_edge_qpos0": 1
    },
    "readlen_profile": {
        "tumor": {"ref_rev_lens": 52, "ref_rev_max": 109, "ref_fwd_max": 151, "alt_lens": [55, 61, 70]},
        "normal": {"ref_rev_lens": 53, "ref_rev_max": 122, "ref_fwd_max": 151, "alt_lens": [53, 56, 73]},
        "note": "alt reads are short but within the local read-length range; site library has mixed short reads"
    },
    "mean_read_BQ": {
        "tumor": {"alt_read_meanBQ": [38.1, 37.9, 37.5], "ref_read_meanBQ_median": 40.8,
                  "alt_site_BQ": [22, 11, 37], "ref_site_BQ_median": 37},
        "normal": {"alt_read_meanBQ": [37.2, 30.6, 37.1], "ref_read_meanBQ_median": 40.5,
                   "alt_site_BQ": [7, 7, 7], "ref_site_BQ_median": 42}
    },
    "position_specific_error_focalisation": {
        "tumor_reverse_reads_at_ref-A_positions_pm60bp": "G observations: 132982237=3 (17 A-reads), all other A positions=0-1 (245:1, 270:1)",
        "normal": "same site 3 G on reverse reads; nearby ref-G site 132982192 shows the identical '3 reverse reads recurrent mismatch' pattern (3/44=6.8%) in the germline sample",
        "both_samples_forward_strand_alt_support": 0
    },
    "matecheck": {
        "tumor_mates_map_at": [132981863, 132981784, 132981908],
        "normal_mates_map_at": [132981835, 132981909, 132981875],
        "note": "mates do not span the locus (fragments ~450-520bp); no mate-overlap double counting; all reads proper pairs"
    }
}
ev["derived_views"] = derived
with open(EV, "w") as fh:
    json.dump(ev, fh, indent=2)

verdict = {
    "variant_id": "VAR0008",
    "verdict": "artifact",
    "p_real": 0.10,
    "confidence": "medium",
    "decisive_features": [
        "alt also in NORMAL: 3/44 (6.8%), all three alt bases at BQ=7 (<20) vs ref median 42",
        "zero forward-strand alt support in both samples: tumor 0/3, normal 0/3 (0/6 total)",
        "tumor alt BQ 22/11/37 vs ref site median 37; 2/3 tumor alt BQ<30, normal 3/3 BQ<20",
        "all 6 alt observations within 22bp of a read edge; tumor read3 alt at exact edge qpos 0/70 (MD 0A69, read starts at variant)",
        "tumor read2 has ADJACENT double mismatch 132982236(C)+132982237(A>G) in its final 9 ref-bases (MD 8C0A45); tumor read1's extra mismatch (132982229, ref G) is a recurrent-error position that also errors in the NORMAL; nearby normal ref-G site 132982192 shows the same '3 reverse-strand recurrent mismatches' pattern",
    ],
    "justification": (
        "IGV-style read: 3/33 G in tumor, but the matched normal shows the same 3 reverse-strand G "
        "observations, all at BQ=7 against ref median 42 - a shared low-level signal, not tumor-specific. "
        "All 6 alt observations sit on reverse-strand reads (forward coverage 13x/17x gives zero support) "
        "and all within ~22bp of a read edge: one tumor alt is the exact first ref-aligned base of its read "
        "(MD 0A69), one carries ADJACENT double mismatches (132982236 C + 132982237 A>G, MD 8C0A45, BQ 11), "
        "the third's extra mismatch (132982229) sits on a recurrent-error position that also errors in the "
        "normal. Normal alt reads are multi-mismatch Q7 reads (NM 1-3). The normal even reproduces the exact "
        "pattern (3 reverse-strand recurrent mismatches at one position) at nearby ref-G site 132982192, "
        "demonstrating position-specific strand-biased error at this locus. 3 distinct fragments and MAPQ "
        "39-60 exclude a duplicate/misalignment stack, but the allele fails the 'absent in normal' test and "
        "shows the geometry of terminal/damage errors, not of a real somatic allele."
    ),
    "key_features": {
        "tumor_depth": 33, "tumor_alt": 3, "tumor_vaf": 0.0909,
        "normal_depth": 44, "normal_alt": 3, "normal_vaf": 0.0682,
        "alt_strand_fwd_tumor": 0, "alt_strand_rev_tumor": 3,
        "alt_strand_fwd_normal": 0, "alt_strand_rev_normal": 3,
        "tumor_alt_baseq": [22, 11, 37], "normal_alt_baseq": [7, 7, 7],
        "tumor_ref_baseq_median": 37.0, "normal_ref_baseq_median": 42.0,
        "tumor_alt_mapq_median": 40.0, "normal_alt_mapq_median": 40.0,
        "tumor_alt_mapq0": 0, "tumor_alt_mapq_lt20": 0,
        "tumor_alt_within_5bp_of_end": 1, "tumor_alt_within_30bp_of_end": 3,
        "normal_alt_within_5bp_of_end": 0, "normal_alt_within_30bp_of_end": 3,
        "tumor_alt_nm_median": 2.0, "tumor_alt_nm_max": 2.0, "normal_alt_nm_max": 3.0,
        "tumor_alt_softclipped_reads": 0, "normal_alt_softclipped_reads": 0,
        "tumor_alt_distinct_fragment_starts": 3, "normal_alt_distinct_fragment_starts": 3,
        "tumor_alt_duplicates": 0, "tumor_alt_secondary_or_supplementary": 0,
        "tumor_alt_at_exact_read_edge_qpos0": 1,
        "adjacent_double_mismatch_reads_tumor": 1,
        "strand_bias_fisher_p_tumor": 0.26136, "strand_bias_fisher_p_normal": 0.2722
    },
    "reasoning_steps": [
        "1. Ran shared extractor: tumor 3/33 alt (9.1%), normal 3/44 alt (6.8%) - same low-level allele in BOTH samples; red flag for germline/shared artifact.",
        "2. Copied shared extractor to VAR0008_extractor.py; built deep_view.py (per-read QNAME/mate/CIGAR/MD, MD mismatch lists, +/-30bp strand-aware window pileup) and targeted_checks.py (qpos orientation check, read-length/BQ profiles, MD mismatch inventory +/-60bp).",
        "3. All 6 alt observations (tumor+normal) are reverse-strand reads; forward coverage is 13x/17x with zero forward alt - strand-symmetric coverage, one-sided support.",
        "4. qpos convention verified against MD tags: pileup qpos is ref-forward; for these reverse reads qpos 0 is the ref-left edge (final sequenced cycles). Tumor alt qpos = 0, 9, 15; normal 20-from-end, 22-from-end, 9 - every alt observation within ~22bp of a read edge, one exactly at the edge (read starts precisely at the variant, MD 0A69).",
        "5. MD context of tumor alt reads: one read with adjacent double mismatch (132982236 C-mismatch immediately before the 132982237 A>G, BQ 11); one read with an extra mismatch at 132982229 (ref G) that is itself a recurrent-error site (also errors in the normal); reads' remaining sequence is otherwise clean (NM 1-2).",
        "6. Normal alt reads are junk-quality multi-mismatch reads: site BQ 7/7/7 (all <20), NM up to 3, two of them carry additional mismatches including at 132982192 and 132982211.",
        "7. Error inventory +/-60bp shows focal concentration of reverse-strand errors at this exact site (3 at 132982237 vs 0-1 at any other position in either sample) and, in the normal, an identical 3-read recurrent mismatch pattern at ref-G site 132982192 (~45bp away) - demonstrating that position-specific reverse-strand error clusters occur as artifact in this library pair.",
        "8. Anti-artifact checks: 3 distinct fragment starts in each sample (not a duplicate stack), MAPQ 39-60 (no MQ0/<20), no soft-clip, no duplicates/secondary/supplementary, mates proper and distant (no overlap double-counting, fragment lengths ~450-520bp), alt read lengths (53-73bp) within the local read-length range. None of these rescues the allele: a real 9% somatic clone must be absent from the normal and should not appear exclusively on one strand clustered at read ends with adjacent-mismatch signatures.",
        "9. Verdict: technical artifact (terminal/cycle-error + recurrent-motif error process affecting reverse-strand reads at this site in both libraries). p_real=0.10; residual probability reflects that 3 reads cannot be inspected on both strands and one tumor read is high-quality in isolation."
    ]
}
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0008/adjudication.json", "w") as fh:
    json.dump(verdict, fh, indent=2)
print("written")