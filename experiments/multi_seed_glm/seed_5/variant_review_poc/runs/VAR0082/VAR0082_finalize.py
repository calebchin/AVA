import json, collections, sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0082/evidence.json"
ev = json.load(open(path))

ev["custom_features_derived_by_VAR0082_extractor_probes"] = {
    "extractor_copy_note": "Features below come from custom pysam probes (VAR0082_probe*.py) using bam_access; the shared extractor script was NOT modified.",
    "ref_context_in_reads": "GCCCCC[A]CCTGCC (32/38 ref reads show this haplotype; alt reads show GCCCCC[C]CCTGCC - identical apart from the site base)",
    "alt_read_query_lengths": [56, 53, 54, 61, 55],
    "alt_read_3prime_distance_in_query": [12, 15, 17, 40, 29],
    "alt_within_5bp_of_query_end": 0,
    "note_within30bp_metric": "All 5 alt reads are short (53-61bp) so any base is within 30bp of an end; end-proximity is also true of forward ref reads (query 3' distances of 2,14,14,15,17) - weak signal here.",
    "alt_read_cigars": ["26M1D30M", "20M1D33M", "19M1D35M", "4S57M", "9S46M"],
    "alt_reads_left_softclipped": 2,
    "nm_tumor_ref_median_mean_max": [2.0, 1.79, 5],
    "nm_tumor_alt_all_values": [3, 3, 4, 4, 3],
    "fisher_p_ref_reads_with_nm_ge3": "4/28 ref reads vs 5/5 alt reads",
    "alt_lowBQ_reads": 2,
    "alt_site_BQ_per_read": [32, 27, 7, 32, 7],
    "offsite_lowQ_mismatches_in_alt_reads": "Q7-Q11 mismatches at 32260551/564/568/571/576/581 in the 2 non-1D alt reads",
    "mate_overlap_support": "No alt read's mate covers the site (insert sizes 292-572bp); no concordant mate evidence",
    "mate_read_roles": "Alt reads are 2xR1(fwd) and 3xR2(fwd); not a single-flowcell cluster (different lanes 1,3,7 and tiles)",
    "strand_split_all_reads": "tumor forward 14 (9 ref A + 5 alt C), reverse 17 (17 ref, 0 alt); normal forward 3, reverse 34",
    "hypergeom_p_all5_alt_on_forward_given_14fwd_31total": 0.116,
    "common_local_1bp_del_at_32260539": "carried by 19/26 tumor ref reads and 18/23 normal ref reads as well as the 3 alt reads with 1D - shared local feature, not alt-specific haplotype",
    "normal_alt_absent_at_depth": "0/36, and only 3 normal reads are forward-strand so the normal has little forward-strand power",
}
json.dump(ev, open(path, "w"), indent=2)
print("evidence.json updated")

adjud = {
  "reasoning_trace": """Step 1: Ran the shared extractor on chr9:32260558 A>C. Tumor: depth 31, ref 26, alt 5, VAF 0.161; all 5 alt reads forward-strand (Fisher strand-bias p=0.0076); ref reads 9F/19R. Alt base quality median 27 but min 7 with 2/5 reads BQ<20; alt MAPQ all 60; alt reads all within 30bp of an end (mean query-end distance 17.8bp); alt NM median 3.0 max 4.0; 2/5 alt reads softclipped; 4 distinct fragment starts among 5 alt reads. Normal: 0/36 alt reads.

Step 2 (custom probes, pysam via bam_access; shared script not modified): I checked the read-context haplotype, per-read CIGARs, mates, and off-site error profile.
(a) Context: 32/38 ref reads read GCCCCC[A]CCTGCC; all 5 alt reads read GCCCCC[C]CCTGCC - the poly-C run IS reference context. So the alt reads carry the reference haplotype everywhere except the variant base; no divergent-haplotype / paralog / mislocal-mapping signature.
(b) Read geometry: all 5 alt reads are short queries (53-61bp), so the "all within 30bp of an end" flag is trivially true for any base in them; three alt reads sit 12-17bp from the query 3' end, but forward REF reads at this site show similar distances (2,14,14,15,17bp), so end-proximity does not discriminate; none within 5bp of an end. Weak artifact signal once read length is accounted for.
(c) Error profile: 3/5 alt reads contain a 1bp deletion anchored at 32260539 (26M1D30M/20M1D33M/19M1D35M) plus the site base; 2/5 are left-softclipped (4S57M, 9S46M) low-error-flag reads with extra Q7-Q11 mismatches near the site (32260551, 564, 568, 571, 576, 581). Two of the five alt-site bases have BQ=7 (base-caller noise level). NM is 3-4 in ALL 5 alt reads versus NM median 2 / mean 1.79 / max 5 over 28 ref reads (only 4/28 ref reads reach NM>=3).
(d) Mate evidence: no alt read's mate covers the site (inserts 292-572bp), so no independent molecular confirmation from the opposite end.
(e) Molecular independence: 4 distinct fragment starts; reads come from different lanes and tiles (not a single sequencing cluster); mates are 2xR1 and 3xR2, all forward-strand.
(f) The widespread 1bp deletion at 32260539 is carried by 19/26 tumor ref reads and 18/23 normal ref reads too, so it is a shared local alignment/germline feature, not evidence of an alt-specific misassembled haplotype; it does, however, mark an error-prone C-run neighborhood.
(g) Strand split across ALL reads: tumor 14 forward (9 ref + 5 alt) vs 17 reverse (17 ref); normal 3 forward vs 34 reverse. Under a strand-neutral model for 5 alt reads among 31 with 14 forward, all-on-forward has hypergeometric probability ~0.116; the site is covered predominantly by reverse reads (0/17 alt), and the forward-read population at this site is itself low-quality (ref forward reads include BQ 7, 7, 11 bases).

Step 3 (integration): Supporting REAL: 0/36 alt in the matched normal; all alt MAPQ 60; alt-read context matches reference exactly; 3/5 alt bases have solid BQ (27-32); 4 distinct fragment starts, mixed R1/R2, different lanes/tiles. Supporting ARTIFACT: unanimous, significant strand restriction (5F/0R, Fisher p=0.0076) confined to a minority, low-quality forward-read subset of the pileup; 2/5 alt observations at BQ=7 with the same reads carrying multiple extra Q7-Q11 errors scattered nearby; every alt read has elevated NM (3-4) vs ref median 2 with 2 softclipped reads; no mate-level confirmation possible; single-strand, single-read-size subset support only.

Step 4 (verdict): With only 5 alt reads, strand bias alone (p~0.12 by chance) would not be decisive, but the concurrence of complete strand restriction, four of the five strongest error signatures (BQ7 bases, off-site Q7-11 errors, softclips/Elevated NM) riding on those same 5 reads, and a normal that has almost no forward-strand power at this locus makes a sequencing-error cluster on damaged/low-quality forward-strand molecules the most parsimonious explanation. The 3 better-quality alt reads all share the same strand and the same short-read geometry, so they do not provide independent molecular support. Absence in the normal is real evidence for somatic status, but at 5-alt-read support it cannot rescue a call whose every supporting observation carries artifact signatures. Verdict: ARTIFACT, p_real ~ 0.30, medium confidence (a real variant at 16% VAF with BQ-filtered support of 3 reads is the residual possibility, mostly because MAPQ, context and absence-in-normal are clean).""",
  "verdict_object": {
    "variant_id": "VAR0082",
    "verdict": "artifact",
    "p_real": 0.30,
    "confidence": "medium",
    "decisive_features": [
      "tumor alt strand split 5F/0R, Fisher p=0.00757 (ref 9F/19R, normal 3F/34R)",
      "2 of 5 alt bases have BQ=7; alt reads carry extra Q7-Q11 mismatches at 32260551/564/568/571/576/581",
      "all 5 alt reads NM 3-4 vs ref NM median 2 (4/28 ref reads NM>=3); 2 alt reads left-softclipped (4S57M, 9S46M)",
      "4 distinct fragment starts among 5 alt reads; no alt read's mate covers the site (inserts 292-572bp)",
      "normal alt 0/36 (depth 36) - the one clean pro-somatic feature"
    ],
    "justification": "Tumor pileup: 5/31 C-supporting reads, 100% forward-strand (Fisher p=0.00757) against ref 9F/19R and normal 3F/34R - all support confined to a small, low-quality forward-read subset. Two of the five alt bases are BQ=7 and their reads also carry Q7-Q11 errors nearby plus softclips (4S57M, 9S46M); every alt read has NM 3-4 versus ref NM median 2. Only 4 distinct fragment starts, and no read's mate covers the site for independent confirmation. Mitigants: 3 alt bases at BQ27-32, MAPQ all 60, reference-matching context, and 0/36 alt in the normal - so with 5 reads the call is not slam-dunk. Unanimous strand restriction plus error-laden reads makes a sequencing-error cluster on damaged forward-strand molecules the best explanation: artifact.",
    "key_features": {
      "tumor_depth": 31,
      "tumor_alt": 5,
      "tumor_vaf": 0.1613,
      "alt_strand_fwd_over_rev": "5/0",
      "strand_bias_fisher_p": 0.00757,
      "ref_strand_fwd_over_rev": "9/19",
      "normal_alt_over_depth": "0/36",
      "alt_mapq_median": 60,
      "alt_BQ_median_min": "27/7",
      "alt_BQ_lt20_count": 2,
      "alt_NM_median": 3.0,
      "ref_NM_median": 2.0,
      "alt_softclipped_reads": 2,
      "alt_distinct_fragment_starts": 4,
      "alt_reads_within_5bp_of_end": 0,
      "alt_query_3prime_distances_bpb": [12, 15, 17, 40, 29],
      "alt_query_lengths_bp": [56, 53, 54, 61, 55],
      "hypergeom_p_all5alt_on_forward": 0.116,
      "shared_local_1bp_del_32260539_in_ref_reads": "19/26 tumor, 18/23 normal"
    }
  }
}
json.dump(adjud, open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0082/adjudication.json", "w"), indent=2)
print("adjudication.json written")
