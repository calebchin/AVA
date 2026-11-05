"""Deep-dive copy of extract_pileup_features.py for VAR0001 (chr2:37379311 A>G).

Changes vs shared script:
  1. Dump per-alt-read identity details: qname, read1/read2 flag, mate position,
     template length, insert orientation, to test whether several alt reads are
     just the two mates of a few fragments (independent-molecule check).
  2. Dump the full mismatch profile of each alt read across its aligned span
     (positions + ref/observed bases) to see whether the alt base sits inside a
     local cluster of mismatches (misalignment/context-error signature).
  3. Local window (40bp) error profile in tumor and normal: per-position count of
     non-reference bases among all reads, to gauge background error rate and
     whether this site is an isolated alt or part of a noisy patch.
"""
import json, sys, os, collections
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr2", 37379311, "A", "G"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0001/deep_view.json"

def softclip_len(a):
    if a.cigartuples is None: return 0
    return sum(l for op, l in a.cigartuples if op == 4)

def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    report = {"variant": f"{CHROM}:{POS1} {REF}>{ALT}"}

    # --- site detail per sample
    def site_detail(bam):
        recs = []
        for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != POS0: continue
            for pr in col.pileups:
                a = pr.alignment
                qpos = pr.query_position
                base = a.query_sequence[qpos].upper() if (qpos is not None and a.query_sequence) else None
                rec = dict(
                    qname=a.query_name, base=base, skip=(qpos is None),
                    bq=int(a.query_qualities[qpos]) if (qpos is not None and a.query_qualities is not None) else None,
                    strand=("-" if a.is_reverse else "+"),
                    read1=a.is_read1, read2=a.is_read2,
                    mate_start=int(a.next_reference_start) if a.next_reference_start > 0 else None,
                    tlen=int(a.template_length),
                    start=int(a.reference_start), end=int(a.reference_end),
                    mapq=int(a.mapping_quality), softclip=softclip_len(a),
                    dup=a.is_duplicate, sec=a.is_secondary, supp=a.is_supplementary, qc=a.is_qcfail)
                try: rec["nm"] = int(a.get_tag("NM"))
                except KeyError: rec["nm"] = None
                recs.append(rec)
        return recs

    t_site = [r for r in site_detail(bt) if not (r["dup"] or r["sec"] or r["supp"] or r["qc"])]
    n_site = [r for r in site_detail(bn) if not (r["dup"] or r["sec"] or r["supp"] or r["qc"])]

    t_alt = [r for r in t_site if r["base"] == ALT and not r["skip"]]

    # --- fragment grouping of alt reads: mates of same template share qname
    frags = collections.defaultdict(list)
    for r in t_alt:
        frags[r["qname"]].append(r)

    # --- mismatch profile across the aligned span of each alt read, plus
    #     same-fragment mates. Build ref-less comparison via per-position base tally.
    # For every read overlapping window, collect bases per ref position -> compare
    # against the consensus (majority base) to flag mismatches.
    win = 120
    per_read = collections.defaultdict(dict)
    base_tally = collections.defaultdict(collections.Counter)
    for col in bt.pileup(CHROM, POS0 - win, POS0 + win, stepper="nofilter",
                         max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or a.query_sequence is None:
                continue
            if not (a.query_name in frags or (a.query_name in {r.split('/')[0] for r in frags})):
                pass
            b = a.query_sequence[qpos].upper()
            per_read[(a.query_name, a.is_read2)][p] = b
            base_tally[p][b] += 1
    consensus = {p: c.most_common(1)[0][0] for p, c in base_tally.items()}

    alt_read_mismatches = {}
    for q, rlist in frags.items():
        for r in rlist:
            key = (q, r["read2"])
            spans = per_read.get(key, {})
            mm = [(p, spans[p], consensus.get(p), "AT-CONSENSUS" if spans.get(p) != consensus.get(p) else "")
                  for p in sorted(spans) if spans.get(p) != consensus.get(p)]
            alt_read_mismatches[f"{q}/{'r2' if r['read2'] else 'r1'}"] = mm
    report["tumor_site_reads"] = t_site
    report["normal_alt_reads"] = [r for r in n_site if r["base"] == ALT and not r["skip"]]
    report["tumor_alt_fragment_groups"] = {q: [(r["read1"], r["read2"], r["start"], r["tlen"], r["strand"], r["mate_start"]) for r in rl] for q, rl in frags.items()}
    report["tumor_alt_read_mismatches_vs_consensus"] = alt_read_mismatches

    # --- local 60bp window error profile (non-consensus base counts per position)
    profile = []
    for p in sorted(base_tally):
        c = base_tally[p]
        d = sum(c.values())
        cons = consensus[p]
        noncons = d - c.get(cons, 0)
        # alt-base count at the variant position itself is expected
        profile.append({"pos": p + 1, "depth": d, "consensus": cons,
                        "nonconsensus": noncons,
                        "noncons_frac": round(noncons / d, 4) if d else None})
    hot = [p for p in profile if p["pos"] != POS1 and p["noncons_frac"] >= 0.05 and p["depth"] >= 10]
    report["window_error_profile_hotspots"] = hot
    report["window_max_noncons_frac_offsite"] = max(
        (p["noncons_frac"] for p in profile if p["pos"] != POS1 and p["depth"] >= 10), default=None)

    # --- same window in normal: alt count per position, esp. this site
    n_tally = collections.defaultdict(collections.Counter)
    for col in bn.pileup(CHROM, POS0 - win, POS0 + win, stepper="nofilter",
                         max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_qcfail or a.is_duplicate:
                continue
            qpos = pr.query_position
            if qpos is None or a.query_sequence is None:
                continue
            n_tally[p][a.query_sequence[qpos].upper()] += 1
    report["normal_window_altG_counts"] = {p + 1: c.get("G", 0) for p, c in sorted(n_tally.items())
                                           if c.get("G", 0) > 0 and p != POS0}
    report["normal_site_G_count"] = n_tally[POS0].get("G", 0)
    report["normal_site_depth"] = sum(n_tally[POS0].values())

    bt.close(); bn.close()
    with open(OUT, "w") as fh:
        json.dump(report, fh, indent=2, default=str)
    print(json.dumps({k: v for k, v in report.items() if k not in ("tumor_site_reads",)}, indent=2, default=str)[:6000])

if __name__ == "__main__":
    main()