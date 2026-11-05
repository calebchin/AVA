"""Merge derived features into evidence.json and write adjudication.json for VAR0117."""
import json

BASE = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0117"

with open(BASE + "/evidence.json") as f:
    ev = json.load(f)

ev["derived_features"] = {
    "method_note": "features from my modified extractor copy (deepdive.py, context.py, indels.py): "
                   "per-read CIGAR/indel scan +/-60bp, mismatch spectrum +/-150bp with strand/BQ/distance-from-end, "
                   "reference context, mate-fragment overlap check. Shared extract_pileup_features.py used unmodified "
                   "for the base record; bam_access.py copy patched only to point at the workspace data/ index dir.",
    "ref_context_96869812_96869824": "GTAATC[C]CAGCTA",
    "indels_within_60bp_tumor": 0,
    "indels_within_60bp_normal": 0,
    "alt_reads_per_strand": {"fwd": 3, "rev": 0},
    "alt_fwd_frac_of_forward_coverage": 0.2,
    "prob_all3_alt_fwd_if_real": 0.062,
    "prob": "P(>=3 alt reads all fwd | fwd/rev coverage 15/23) = (15/38)^3",
    "alt_reads_within_8bp_of_3p_end": 2,
    "reads_at_site_within_8bp_of_end_frac": 0.421,
    "alt_read_extra_mismatch": {
        "read": "K00139:315:HKKFGBBXX:5:1113:12784:10950",
        "detail": "carries A>G at 96869815 (BQ42, dEnd 11) besides the site C>G (BQ42, dEnd 8); NM=2; no indel/shift explains it",
    },
    "adjacent_phantom_A>G_96869815_reads": 2,
    "adjacent_phantom_detail": "A>G at 96869815 supported by 2 independent fragments, both '+' strand, both dEnd~11 (BQ42, BQ22); "
                               "also T>A at 96869811 (+ strand, BQ22, dEnd 10) one read",
    "tumor_mismatch_events_pm150bp": 37,
    "tumor_mismatch_fwd_strand_frac": 0.76,
    "normal_mismatch_events_pm150bp": 31,
    "region_error_profile": "one-off mismatches: mostly single-count, BQ 7-22 (many BQ11), median ~11-24 bp from read end, "
                            "skewed to + strand in BOTH samples (~75%)",
    "normal_fwd_reads_at_site": 20,
    "normal_fwd_C>G_at_site": 0,
    "alt_fragment_mates_cover_site": 0,
    "alt_fragment_spans": "~345-506bp FR, mates all land 96870091-96870177, none overlap the site",
    "dup_sec_supp_among_alt": 0,
}

with open(BASE + "/evidence.json", "w") as f:
    json.dump(ev, f, indent=2)

reasoning_trace = """STEP 1 - Setup and blind constraints.
Ran the shared extractor verbatim for chr12:96869818 C>G (VAR0117): tumor depth 38, ref 35, alt 3, VAF 0.079;
normal depth 52, alt 0. Saved to evidence.json. I then copied extract_pileup_features.py plus bam_access.py into
my own run dir (patching the copy's index path constant only, no feature logic changed) and wrote three custom
analysis scripts (deepdive.py, context.py, indels.py) to look per-read at the locus: full per-read mismatch
positions with strand/base-quality/distance-from-end, an indel scan +/-60bp in both samples, the reference
context, and a mate-fragment overlap check. All evidence below is read-level only.

STEP 2 - The three alt reads, one at a time (tumor, all at MQ60, all proper-pair, none dup/secondary/supplementary, no soft clips):
  R1 5:1113:12784:10950 (+ strand, len 123): site base G at BQ42, 8 bp from the 3' end. NM=2: it ALSO carries
     A>G at 96869815 (BQ42, 11 bp from the same end). Two independent BQ42 substitutions 3 bp apart, both in the
     last 11 bp of one read, neither corroborated by any of the other 37 or by any normal read = the classic
     footprint of a noisy read end, not of a real allele.
  R2 5:2206:24487:12972 (+ strand, len 100): site G at BQ37, 7 bp from the 3' end. NM=1, otherwise clean.
  R3 1:1107:20274:19987 (+ strand, len 89): site G at BQ22, 41 bp from the end (mid-read). NM=1, otherwise clean.
  After discounting R1, the effective evidence is 2 reads, one of which calls the site at only BQ22.

STEP 3 - Strand. All 3 alt reads are forward strand; 0 of 23 reverse reads at the site are alt. Fisher p = 0.054.
Forward coverage at the site is 15 reads vs 23 reverse, so if the variant were real at VAF ~8% the probability of
all three alt reads landing on + strand by chance is about (15/38)^3 = 0.062. That is a direct 1-in-16 hit
against the real hypothesis, and it is exactly the signature of a one-strand error process.

STEP 4 - Read-position enrichment. 2 of 3 alt reads sit within 8 bp of the read 3' end; the baseline fraction of
all 38 site reads within 8 bp of an end is 16/38 = 0.42, so end placement is mildly enriched (expected ~1.26 of 3,
observed 2). Weak on its own; not over-weighted.

STEP 5 - The adjacent phantom variant (my strongest finding). The A>G at 96869815 in R1 is not alone: a second
independent tumor fragment (5:1101:7262:20092, + strand, BQ22, 11 bp from its end) shows the same A>G, and a third
+ strand read shows T>A at 96869811 (BQ22, 10 bp from end). So within 8 bp of our site there are three different
low-VAF candidate changes (96869811 T>A, 96869815 A>G, 96869818 C>G), every one of them 100% forward-strand,
every read-end-localized, none present in the normal (52x). Two or three independent subclonal SNVs within 8 bp
of each other, each confined to one strand, are not a plausible tumor genotype; a shared forward-strand read-end
error process in this tumor library is.

STEP 6 - Region-wide error spectrum. In +/-150 bp the tumor has 37 one-off mismatch events and the normal 31,
virtually all single-count, mostly BQ 7-22 (many BQ11), median ~11-24 bp from read ends, and ~75-76% on the
+ strand in BOTH samples. So + strand skew of errors is a general property of these libraries' read ends, which
makes the 3/0 strand skew of our alt reads fit the error model naturally and the real-SNV model poorly.

STEP 7 - Checks that could have rescued the variant, and what they said. (a) Indels: zero within 60 bp in either
sample, so the R1 double mismatch is not an alignment shift. (b) Mapping: all alt reads MQ60, no soft clips,
NM<=2, 3 distinct fragment starts, no duplicates - a clean-looking alignment, but this cannot rescue strand and
the phantom-cluster evidence. (c) Confounded positions: several forward REF reads at the same near-end positions
of the alt reads call the reference C at BQ42, so position-in-read alone is not sufficient to cause the error;
what matters is the strand-restricted, cluster-flanked nature of the calls. (d) Fragment evidence: the alt
fragments span ~345-506 bp and their mates never cover the site, so no mate corroboration is available either
way, and no duplicate stack exists (rules out the PCR-duplicate flavor of artifact, not the end-error kind).

STEP 8 - The normal. 0 alt in 52x (20 forward / 32 reverse reads, ref C throughout). This firmly excludes germline
(a het would be ~26/52) and is compatible with both a tumor-specific subclonal SNV and tumor-specific damage or
error burst; it does not distinguish them.

STEP 9 - Integration. Pro-real: solid BQ (42/37/22, none <20), perfect MQ60, 3 distinct fragments, no
duplicates/soft-clips, mid-read support in R3, absent from normal. Pro-artifact: 3/0 strand skew (p=0.054,
~1/16 by chance if real); 2/3 alt reads within 8 bp of a read end; 1 of 3 alt reads demonstrably error-laden
(double BQ42 mismatch cluster at its 3' end); an immediately adjacent phantom variant (96869815 A>G) that is
itself 2/2 forward-strand and read-end-localized; a region-wide forward-strand, read-end error profile; and a
total alt support of only 3 (effectively 2) reads at VAF 7.9%. The positive features are all generic properties
of any pileup slice; the negative ones are specific, converging, and mutually reinforcing.

STEP 10 - Verdict. Technical artifact: forward-strand read-end error cluster flanked by sibling phantom
mismatches, not a somatic SNV. p_real = 0.20 (I keep residual weight because the alt reads are otherwise
high-quality, fragment-distinct, and tumor-exclusive, and n=3 gives wide sampling variance). Confidence: medium."""

verdict_object = {
    "variant_id": "VAR0117",
    "verdict": "artifact",
    "p_real": 0.2,
    "confidence": "medium",
    "decisive_features": [
        "3/3 alt reads on forward strand, 0/23 reverse (Fisher p=0.054); P(all 3 fwd alone if real) = (15/38)^3 = 0.062",
        "2 of 3 alt reads within 8 bp of the 3' read end (dEnd 7 and 8)",
        "1 of 3 alt reads carries an extra uncorroborated A>G at 96869815, BQ42, 3 bp away, same read end (NM=2)",
        "A>G at 96869815 seen in 2 reads, both forward-strand-only, both ~11 bp from read end; T>A at 96869811 likewise (+, dEnd 10) - three phantom changes in 8 bp",
        "3/15 tumor forward reads (20%) show C>G vs 0/20 normal forward reads at 52x; 37 one-off mismatches within +/-150 bp, 76% forward-strand, mostly BQ11, ~11-24 bp from read ends",
    ],
    "justification": (
        "Three alt reads, VAF 7.9%, MQ60, BQ 42/37/22, 3 distinct fragments, 0 in normal at 52x - superficially "
        "clean, but every strand/position signal says error: all 3 alt reads are forward-strand (0/23 reverse; "
        "P=0.062 if real), 2/3 lie within 8 bp of a 3' read end, and one of them carries a second BQ42 phantom "
        "substitution (A>G at 96869815) at the same read end. That phantom is itself supported by two independent "
        "forward-strand reads and is flanked by a T>A at 96869811 - three one-off changes within 8 bp, all "
        "forward-strand, none in the normal, matching a region-wide forward-strand read-end error profile (37 "
        "events/150 bp, 76% fwd, mostly BQ11). Discounting the double-mismatch read leaves 2 effective reads with "
        "one strand-skewed, end-clustered signal. Artifact, not somatic SNV."
    ),
    "key_features": {
        "tumor_depth": 38,
        "tumor_alt": 3,
        "tumor_vaf": 0.0789,
        "normal_depth": 52,
        "normal_alt": 0,
        "alt_strand_fwd": 3,
        "alt_strand_rev": 0,
        "strand_bias_fisher_p": 0.05394,
        "prob_all3_alt_fwd_if_real": 0.062,
        "alt_baseq_median": 37.0,
        "alt_baseq_min": 22.0,
        "alt_baseq_lt20": 0,
        "alt_mapq_min": 60,
        "alt_mapq0": 0,
        "alt_within_8bp_of_end": 2,
        "reads_at_site_within_8bp_of_end_frac": 0.421,
        "alt_nm_median": 1.0,
        "alt_nm_max": 2.0,
        "alt_softclip_reads": 0,
        "alt_distinct_fragment_starts": 3,
        "alt_duplicate_or_secondary": 0,
        "alt_read_with_extra_mismatch": 1,
        "adjacent_phantom_96869815_A>G_reads": 2,
        "adjacent_phantom_96869811_T>A_reads": 1,
        "tumor_mismatch_events_pm150bp": 37,
        "tumor_mismatch_fwd_frac": 0.76,
        "normal_mismatch_events_pm150bp": 31,
        "indels_within_60bp": 0,
        "alt_fragment_mates_covering_site": 0,
    },
}

with open(BASE + "/adjudication.json", "w") as f:
    json.dump({"reasoning_trace": reasoning_trace, "verdict_object": verdict_object}, f, indent=2)

print("evidence.json and adjudication.json written")
print(json.dumps(verdict_object["verdict_object"] if "verdict_object" in verdict_object else verdict_object["verdict"], default=str)[:200])