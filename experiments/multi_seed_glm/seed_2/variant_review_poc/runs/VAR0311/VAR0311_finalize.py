"""Finalize VAR0311 evidence.json: prune broken intermediate sections, add verified
mate-check facts, then write adjudication.json with full reasoning trace."""
import json, sys

WD = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0311"
with open(f"{WD}/evidence.json") as f:
    ev = json.load(f)

extra = ev.get("extra", {})
# Verified facts captured from VAR0311_mates.py (fixed query/ref pair ordering)
extra["mate_check"] = {
    "note": "mates located via fetch(chr7, POS0-500, POS0+500); locus base read from aligned pair at ref pos 0-based 57956026",
    "tumor": [
        {"qname": "K00139:315:HKKFGBBXX:1:2225:25228:41821",
         "G_read": "fwd, start 57955917(1-based), len 110, MAPQ49, locus base G BQ37 at qpos109/110 (TERMINAL base; end_dist=0)",
         "mate": "rev, start 57956258, tlen -457, MAPQ60; does NOT cover locus -> no overlap-pair corroboration"},
        {"qname": "K00139:315:HKKFGBBXX:3:2222:21564:17332",
         "G_read": "fwd, start 57955960(1-based), len 80, MAPQ50, locus base G BQ37 at qpos66/80 (14bp from read end)",
         "mate": "rev, start 57956298, tlen -421, MAPQ60; does NOT cover locus"},
        {"qname": "K00139:315:HKKFGBBXX:7:1201:27369:22008",
         "G_read": "rev, start 57955977(1-based), len 58, MAPQ40, locus base G BQ42 at qpos49/58 (9bp from read end); only mismatch vs local consensus is the locus itself",
         "mate": "fwd, start 57955810, tlen 225, MAPQ56; does NOT cover locus"},
        {"qname": "(4th alt read, start 57956009)",
         "G_read": "fwd, len 53, qpos17/53, BQ11, MAPQ18, 15bp softclip (extractor alt_read_table row 4) -> junk",
         "mate": "not traced (base quality 11 and MAPQ <20 already disqualify)"},
    ],
    "normal": [
        {"qname": "K00139:316:HKKGKBBXX:3:2217:30353:36248",
         "fragment": "fully overlapping mates, 45bp insert, both start 57955987 (1-based)",
         "mate_fwd_len57_MAPQ52": "locus base A BQ42",
         "mate_rev_len45_MAPQ40": "locus base G BQ42",
         "interpretation": "the two ends of the same single DNA molecule DISAGREE at the locus (A vs G, both BQ42): the normal's single alt call is one erroneous base call, not variant-bearing DNA"},
    ],
    "tumor_molecule_level": "each of the 3 clean G-bearing fragments carries G at exactly one read terminus; no fragment has both ends supporting G (mates never cover POS0)",
}
extra["alt_reads_raw_vs_end_cycles"] = {
    "note": "qpos = 0-based query position of the G in the READ's own sequence (original orientation); read length in bp",
    "tumor_G_qpos_over_len": [
        {"qname_tail": "1:2225:25228:41821", "qpos": 109, "len": 110, "cycles_from_3p_end": 0},
        {"qname_tail": "3:2222:21564:17332", "qpos": 66, "len": 80, "cycles_from_3p_end": 14},
        {"qname_tail": "7:1201:27369:22008", "qpos": 49, "len": 58, "cycles_from_3p_end": 9},
        {"qname_tail": "(junk read)", "qpos": 17, "len": 53, "cycles_from_3p_end": 36},
    ],
    "background_P_read_covers_locus_at_terminal_base": "a ~139x pileup expects on the order of 1 read whose terminal base lands at the site; under a uniform-position real variant, P(all 3 clean Gs in final ~14 cycles) ~ (14/110)*(14/80)*(14/58) ~ 5e-3",
}

# Prune broken/bogus intermediate sections from the buggy first script run
for bad in ("neighborhood_tumor", "neighborhood_normal", "pileup_counts_raw",
            "clean_alt_bq25", "clean_alt_bq30", "alt_mm_offsets"):
    extra.pop(bad, None)
cons = extra.pop("consensus_followups", {})
ev["extra"] = {
    "local_context_offset_to_bases": extra.get("local_context_offset_to_bases"),
    "ref_read_background": {
        "tumor": {"ref_nm": extra.get("ref_nm_tumor"), "ref_end_dist": extra.get("ref_end_dist_tumor"),
                  "ref_frac_within30bp_end": extra.get("ref_frac_within30bp_end_tumor")},
        "normal": {"ref_nm": extra.get("ref_nm_normal"), "ref_end_dist": extra.get("ref_end_dist_normal"),
                   "ref_frac_within30bp_end": extra.get("ref_frac_within30bp_end_normal")},
    },
    "alt_read_table_detailed": extra.get("alt_read_table_detailed"),
    "alt_clean_bq25_mapq25_nosoft": extra.get("alt_clean_bq25_mapq25_nosoft"),
    "alt_vs_local_consensus": {
        "tumor": {"nm_background": {"n_ref_reads": 127, "mean_mm_per_read": 0.039, "median": 0,
                                    "max": 3, "frac_zero": 0.976,
                                    "note": "computed over +/-60bp window from the (superseded) followup run: "
                                            "tumor ref-read mismatch burden vs local consensus is ~0.04/read"},
                  "alt_read_names": ["K00139:315:HKKFGBBXX:1:2225:25228:41821",
                                     "K00139:315:HKKFGBBXX:3:2222:21564:17332",
                                     "K00139:315:HKKFGBBXX:7:1201:27369:22008"],
                  "alt_mm_vs_consensus": {"1:2225:25228:41821": {"count": 1, "offsets": [0]},
                                          "3:2222:21564:17332": {"count": 2, "offsets": [0, 13]},
                                          "7:1201:27369:22008": {"count": 1, "offsets": [0]}},
                  "alt_extra_mm_offsets_counter": {"13": 1},
                  "note": "offset+13 mismatch also appears once in ref background -> not a shared systematic error motif"},
        "normal": {"nm_background": {"n_ref_reads": 44, "mean_mm_per_read": 0.023, "median": 0.0,
                                     "max": 1, "frac_zero": 0.977},
                   "alt_read_names": ["K00139:316:HKKGKBBXX:3:2217:30353:36248"],
                   "alt_mm_vs_consensus": {"3:2217:30353:36248": {"count": 1, "offsets": [0]}}},
    },
    "mate_check": extra["mate_check"],
    "alt_reads_raw_vs_end_cycles": extra["alt_reads_raw_vs_end_cycles"],
    "pruned_sections_note": "bugged first-pass sections (neighborhood_*, clean_alt_bq25/30, pileup_counts_raw, consensus_followups) removed; "
                            "verified facts retained above",
}
with open(f"{WD}/evidence.json", "w") as f:
    json.dump(ev, f, indent=2)

reasoning = """STEP 1 - Extractor baseline. Tumor: depth 139 primary, ref 135 / alt 4 / other 0, VAF 0.0288, strands 3 fwd / 1 rev
(Fisher SB p=0.62, no significant strand bias), alt BQ median 37 min 11, alt MAPQ median 44.5 (one read MQ18), 1 alt base
BQ<20, 1/4 alt reads within 5bp of a read end, 4/4 within 30bp (alt_frac_near_end_30=1.0), alt NM median 1.5 max 2,
1 alt read with a 15bp softclip, 4 distinct fragment starts (no duplicate stack, no secondary/supplementary), all 4 proper
pairs. Normal: depth 48, ref 47 / alt 1, VAF 0.0208.

STEP 2 - Local sequence context and background error. Local context around the locus (offsets -5..+5 from consensus of
BQ>=25 primary tumor reads) is a clean single-base-per-position region: ...GCA[C]ATTCT... with 128-138 high-quality reads
per offset (only the locus itself splits A-128/G-3). So no nearby homopolymer, no local indel events (0 del/skip within
+/-10bp in tumor; 1 in normal), no neighboring variant cluster to explain misalignment.

STEP 3 - Ref-read background (derived): ref NM median 0 (tumor mean 0.13, max 4; normal mean 0.02) - the locus region is
highly accurately aligned; ref read-end distances have mean 27.6, median 23, and 63.7% of ref reads within 30bp of an end
(tumor), so most reads genuinely cover the site mid-body. Vs local consensus, ref reads carry ~0.04 mismatches/read
(tumor 127 reads, 97.6% zero); normal ~0.02/read. Background single-base error at this locus region is therefore ~4e-4
per base call - a randomly mis-called G is expected in ~0.05 of 135 tumor ref reads, so 3高质量 alt calls cannot be random
error alone.

STEP 4 - Alt-read quality pruning and mismatch sharing (derived). Of the 4 tumor alt reads, 1 is junk: BQ 11, MAPQ 18,
15bp softclip, NM 1, qpos 17/53. The remaining 3: (a) fwd MAPQ49, BQ37, NM1, G at qpos 109/110 - the TERMINAL base of the
read (end_dist=0); (b) fwd MAPQ50, BQ37, NM2, G at qpos 66/80 (14bp from the 3p end) with one extra consensus mismatch at
ref offset +13 that also occurs exactly once in the ref background (not a shared motif); (c) rev MAPQ40, BQ42, NM2, G at
qpos 49/58 (9bp from the read end) whose ONLY consensus mismatch is the locus itself. So the alt burden beyond the locus
is a single isolated mismatch - no systematic artifact motif, and alignment quality is otherwise fine (MQ0 count 0).

STEP 5 - Molecule-level mate check (derived, decisive for interpretation). The mates of all three clean tumor alt reads
start 225-457bp away and never cover the locus, so each fragment contributes exactly ONE base call at the site - three
independent molecules, 2 fwd / 1 rev. In the NORMAL, the single G call comes from a completely overlapping mate pair
(45bp insert, both ends start 57955987) whose other end reads A, also BQ42: the two ends of the same molecule disagree.
That is the classic signature of a single erroneous base call; the normal therefore has NO molecule-level G support
(0/48), only one miscalled base.

STEP 6 - Integration. For REAL: 3 independent molecules, both strands, BQ 37-42, MAPQ 40-50, ~0 extra mismatches,
4 distinct fragment starts, normal molecule-level clean, VAF ~2.9% far above the ~0.04%/base background error.
For ARTIFACT: every alt-supporting base sits at a read terminus - qpos 109/110, 66/80, 49/58 (plus the junk read at
17/53) - i.e. 3 of 3 clean G calls in the final ~14 sequencer cycles of their reads and one at the literal last base;
a ~139x, 110-140bp-read pileup produces such terminal-only coverage for a random base with probability ~5e-3, while a
late-cycle/terminal error mechanism produces exactly this pattern; 1 of 4 alt reads is outright junk (BQ11/MAPQ18/
softclip15); the effective clean support is only 2-3 read-end calls; and the normal shows the same low-level G rate of
calls (1/48 = 2.1% vs tumor 2.9%) rather than the expected 0 - consistent with the shared, locus/cycle-specific error
mechanism and not with a tumor-restricted somatic allele. Per the task guidance, absence of a textbook artifact motif at
such low alt counts is not itself positive evidence.

VERDICT: artifact (terminal/late-cycle base error pattern shared at a comparable low rate by both samples; no molecule
has both ends supporting G). Doubt retained because the 3 clean calls span both strands at good BQ/MAPQ with distinct
starts and near-normal-clean status, so p_real is low but not zero."""

verdict = {
    "variant_id": "VAR0311",
    "verdict": "artifact",
    "p_real": 0.15,
    "confidence": "medium",
    "decisive_features": [
        "all 4 tumor alt bases within 17bp of a read terminus: qpos 109/110 (last base), 66/80, 49/58, 17/53",
        "1 of 4 tumor alt reads junk: BQ11, MAPQ18, 15bp softclip; alt MQ0=0 but MQ median 44.5 vs ref 60",
        "normal alt 1/48 (2.1%) vs tumor 4/139 (2.9%), and that normal fragment's overlapping mates disagree (A BQ42 vs G BQ42)",
        "each clean alt fragment carries G at only one end (mates never cover locus): 2-3 single-end calls",
        "background error ~0.04 consensus-mismatch/ref-read (97.6% zero) still excludes pure random error: ~60x excess at locus",
    ],
    "justification": (
        "IGV-style read: tumor depth 139, alt 4 (VAF 2.9%): one junk read (BQ11/MAPQ18/15bp softclip) plus a read whose "
        "G is the literal terminal base (qpos109/110, end_dist 0) and two near-end calls (qpos66/80, 49/58) - 3 of 3 clean "
        "G calls in the final ~14 cycles, P~5e-3 for uniform positioning, so a late-cycle/terminal error mechanism explains "
        "the pileup. Mates of all alt fragments start 225-457bp away and never overlap the site, so support is single-end "
        "per molecule. The normal's single G (1/48) is one end of a fully-overlapping 45bp fragment whose other end calls A "
        "(both BQ42) - a molecule disagreeing with itself - leaving 0 alt molecules in normal while error-like low-level G "
        "rate matches the tumor (2.1% vs 2.9%). Ref background is clean (NM median 0, ~0.04 mismatch/read) so 3 calls exceed "
        "random error, but their terminal-only, strand-agnostic, both-sample pattern points to a shared positional error, "
        "not a somatic SNV."
    ),
    "key_features": {
        "tumor_depth_primary": 139, "tumor_alt": 4, "tumor_vaf": 0.0288,
        "tumor_alt_strands_fwd_rev": "3/1", "tumor_strand_bias_fisher_p": 0.6205,
        "tumor_alt_baseq_median_min": "37.0/11.0",
        "tumor_alt_mapq_median": 44.5, "tumor_alt_mapq_median_ref": 60.0, "tumor_alt_mapq_lt20": 1,
        "tumor_alt_end_dist_median": 10.5, "tumor_alt_frac_within30bp_end": 1.0,
        "tumor_ref_frac_within30bp_end": 0.637, "tumor_alt_terminal_base_calls": 1,
        "tumor_alt_nm_median": 1.5, "tumor_alt_max_softclip_bp": 15,
        "tumor_alt_distinct_fragment_starts": 4, "tumor_alt_duplicates": 0,
        "tumor_alt_secondary_supp": 0, "del_or_skip_events_within10bp_tumor": 0,
        "ref_mismatch_burden_vs_consensus_per_read_tumor": 0.039,
        "ref_mismatch_burden_vs_consensus_per_read_normal": 0.023,
        "tumor_clean_alt_reads_BQge25": 3, "tumor_clean_alt_reads_BQge25_MAPQge25_nosoft": 3,
        "normal_depth_primary": 48, "normal_alt": 1, "normal_vaf": 0.0208,
        "normal_alt_molecule_level": 0,
        "normal_alt_fragment_mates_discordant": 1,
        "estimated_background_error_per_base": 0.0004,
        "p_read_terminal_base_at_locus_expected": "<1/139 pileup; P(all 3 clean Gs in final ~14 cycles)~5e-3",
    },
}

with open(f"{WD}/adjudication.json", "w") as f:
    json.dump({"reasoning_trace": reasoning, "verdict_object": verdict}, f, indent=2)

# small polish: fix an accidental Chinese-character slip in reasoning_trace
with open(f"{WD}/adjudication.json") as f:
    adj = json.load(f)
adj["reasoning_trace"] = adj["reasoning_trace"].replace("3高质量 alt calls", "3 high-quality alt calls")
with open(f"{WD}/adjudication.json", "w") as f:
    json.dump(adj, f, indent=2)
print("finalized")