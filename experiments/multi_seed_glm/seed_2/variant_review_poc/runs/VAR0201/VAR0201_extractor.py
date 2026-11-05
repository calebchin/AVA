#!/usr/bin/env python
"""VAR0201 deep-dive v2 (copied/extended from shared extract_pileup_features.py).

Corrected coordinate convention: pysam get_aligned_pairs returns
(read_position, reference_position) with 0-based reference positions.

Views added beyond the shared extractor:
  A. fragment-level pileup (overlap-aware): base pattern per fragment
  B. local reference context (+/-25bp) from high-MQ read consensus
  C. per-alt-read mismatches vs consensus across the FULL read (paralog check)
  D. the one fragment carrying both a fwd (NM=0) and rev read near the site
  E. per-alt-read: base at site, plus base/bq of neighbors (slip check)
  F. ref-fragment strand balance and MQ (baseline for comparison)
"""
import json, sys, statistics as st
from collections import Counter, defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM = "chr7"; POS0 = 150163310; REF, ALT = "C", "T"
CTX = 25

def covers_site(aln):
    qp = None
    if aln.query_sequence is None: return None
    for qpos, refpos in aln.get_aligned_pairs(matches_only=True):
        if refpos == POS0:
            qp = qpos; break
    if qp is None: return None
    bq = int(aln.query_qualities[qp]) if aln.query_qualities is not None else None
    return dict(base=aln.query_sequence[qp].upper(), bq=bq, qpos=qp,
                end_dist=min(qp, aln.query_length - 1 - qp))

def window_profile(aln, lo0, hi0):
    prof = {}
    for qpos, refpos in aln.get_aligned_pairs(matches_only=True):
        if lo0 <= refpos < hi0:
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            prof[refpos] = aln.query_sequence[qpos].upper()
    return prof

def main():
    report = {}
    for sname, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        rec = {}

        # ---- fragments at site (dedup overlapping mates by fragment name) ----
        frags = {}
        for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != POS0: continue
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_secondary or aln.is_supplementary or aln.is_unmapped: continue
                cs = covers_site(aln)
                e = frags.setdefault(aln.query_name, dict(name=aln.query_name, dup=bool(aln.is_duplicate), mates=[]))
                e["mates"].append(dict(is_rev=aln.is_reverse, mapq=int(aln.mapping_quality),
                                       nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
                                       dup=bool(aln.is_duplicate), proper=aln.is_proper_pair,
                                       start=int(aln.reference_start) + 1,
                                       mate_start=int(aln.next_reference_start) + 1,
                                       isize=int(aln.template_length),
                                       base=cs["base"] if cs else None,
                                       bq=cs["bq"] if cs else None,
                                       end_dist=cs["end_dist"] if cs else None))

        frags = {k: v for k, v in frags.items() if any(m["base"] for m in v["mates"])}
        pat = Counter(tuple(sorted(m["base"] for m in v["mates"] if m["base"])) for v in frags.values())
        rec["frag_base_patterns"] = {"/".join(k): v for k, v in pat.most_common(12)}
        rec["n_fragments"] = len(frags)

        alt_frags = {k: v for k, v in frags.items() if any(m["base"] == ALT for m in v["mates"])}
        rec["alt_frag_count"] = len(alt_frags)
        rec["alt_frag_multi_mate"] = {k: v["mates"] for k, v in alt_frags.items() if len(v["mates"]) > 1}
        rec["alt_frag_dup_count"] = sum(1 for v in alt_frags.values() if any(m["dup"] for m in v["mates"]))
        rec["alt_frag_names"] = sorted(alt_frags.keys())

        # ---- context consensus from high-MQ reads ----
        votes = defaultdict(Counter)
        for aln in bam.fetch(CHROM, POS0 - CTX, POS0 + CTX + 1):
            if aln.is_secondary or aln.is_supplementary or aln.is_unmapped or aln.is_duplicate: continue
            if int(aln.mapping_quality) < 30: continue
            for rp, b in window_profile(aln, POS0 - CTX, POS0 + CTX + 1).items():
                votes[rp][b] += 1
        consensus = {rp: c.most_common(1)[0][0] for rp, c in votes.items()
                     if sum(c.values()) >= 5 and c.most_common(1)[0][1] >= 0.9 * sum(c.values())}
        rec["context_consensus"] = "".join(consensus.get(rp, "?") for rp in range(POS0 - CTX, POS0 + CTX + 1))
        rec["context_marker_offset"] = CTX

        # ---- per-alt-read full-length mismatches vs consensus (paralog check) ----
        alt_full = []
        for aln in bam.fetch(CHROM, POS0 - 400, POS0 + 400):
            prof = window_profile(aln, POS0 - 400, POS0 + 400)
            bad = [rp for rp, b in prof.items()
                   if rp != POS0 and b != consensus.get(rp, b)]
            altsite = prof.get(POS0)
            alt_full.append(dict(frag=aln.query_name, rev=bool(aln.is_reverse),
                                 mapq=int(aln.mapping_quality), dup=bool(aln.is_duplicate),
                                 start=int(aln.reference_start) + 1,
                                 base_site=altsite,
                                 cpos=covered_site_info(aln),
                                 extra_mismatch_positions=[rp - POS0 for rp in bad],
                                 n_extra=len(bad),
                                 mate_start=int(aln.next_reference_start) + 1,
                                 isize=int(aln.template_length) if aln.template_length else None))
        rec["alt_full_read_detail"] = alt_full
        rec["alt_frags_with_extra_mismatch_fullread"] = sum(
            1 for d in alt_full if d["n_extra"])
        rec["alt_extra_mismatch_positions_hist"] = dict(Counter(
            rp - POS0 for d in alt_full for rp in [r + POS0 for r in d["extra_mismatch_positions"]]))

        # ref-frag baseline
        ref_frags = {k: v for k, v in frags.items() if all(m["base"] != ALT for m in v["mates"]) and any(m["base"] == REF for m in v["mates"])}
        rec["ref_frag_by_strand"] = dict(Counter(("rev" if v["mates"][0]["is_rev"] else "fwd") for v in ref_frags.values()))
        rec["ref_frag_mq_by_strand"] = {
            k: round(st.mean(m["mapq"] for v in ref_frags.values() for m in v["mates"]
                             if m["is_rev"] == (k == "rev")), 1) for k in ("fwd", "rev")}

        report[sname] = rec
        bam.close()

    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0201/deep_evidence2.json", "w") as fh:
        json.dump(report, fh, indent=2)
    for sname, rec in report.items():
        print(f"== {sname} == n_frags={rec['n_fragments']}")
        print(" patterns:", rec["frag_base_patterns"])
        print(" context(+/-25, site at index 25):", rec["context_consensus"])
        print(" ref by strand:", rec["ref_frag_by_strand"], " alt_frag_count:", rec["alt_frag_count"],
              " alt_dup:", rec["alt_frag_dup_count"], " multi-mate alt frags:", list(rec["alt_frag_multi_mate"].keys()))
        print(" alt frags with extra full-read mismatches:", rec["alt_frags_with_extra_mismatch_fullread"])
        print(" alt full detail (site,cigar-ish,extra):")
        for d in rec["alt_full_read_detail"]:
            print("   ", d["frag"], "rev" if d["rev"] else "fwd", "mq", d["mapq"], "dup", d["dup"],
                  "start", d["start"], "site_base", d["cpos"]["base"] if d["cpos"] else None,
                  "bq", d["cpos"]["bq"] if d["cpos"] else None, "end_dist", d["cpos"]["end_dist"] if d["cpos"] else None,
                  "mate_start", d["mate_start"], "isize", d["isize"],
                  "extras(-ctx25/+ctx25):", d["extra_mismatch_positions"] if all(abs(x)>40 for x in [])
                  else [x for x in d["extra_mismatch_positions"]])

def covered_site_info(aln):
    if aln.query_sequence is None: return None
    for qpos, refpos in aln.get_aligned_pairs(matches_only=True):
        if refpos == POS0:
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            return dict(base=aln.query_sequence[qpos].upper(), bq=bq,
                        end_dist=min(qpos, aln.query_length - 1 - qpos))
    return None

if __name__ == "__main__":
    main()