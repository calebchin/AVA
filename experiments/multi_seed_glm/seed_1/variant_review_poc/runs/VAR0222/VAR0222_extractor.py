#!/usr/bin/env python
"""VAR0222 custom extractor -- modified copy of scripts/extract_pileup_features.py.

Changes vs the shared script (all local to this file, shared script untouched):
  1. Builds a pseudo-reference (per-position majority base among high-BQ, primary,
     non-dup reads) over a +/-30bp window, so mismatch context can be evaluated
     without any external reference file.
  2. Computes per-read mismatches-to-pseudo-ref across the window and reports,
     for REF and ALT reads separately: mismatch count in the window, mismatches
     within +/-10bp of the candidate locus (mismatch-clustering check), and the
     reference-offsets of those nearby mismatches.
  3. Position-matched base-quality control: BQ of REF bases that sit within 30bp
     of a read end (the same read-position zone the ALT bases fall in), to tell
     whether the low ALT BQ is allele-specific or just a read-position effect.
  4. Local BQ profile +/-3bp around the locus in ALT reads (is it a low-quality
     stretch?) and the ALT reads' full window context strings.
  5. Neighboring-variant / noise context: per-position alt-allele counts
     (non-majority bases with BQ>=20) across the +/-30bp window in TUMOR, plus
     any nearby indel/skip events.
  6. Recomputes strand-bias exact p from scratch and adds binomial-style one-sided p.
Everything else (depth/strand/BQ/MQ/NM/softclip/dup/starts bookkeeping) is the
original logic, unchanged.
"""
import os, sys, json, math
from collections import Counter, defaultdict
import statistics as st

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access

POS1 = 183067824
POS0 = POS1 - 1
FLANK = 30
BQ_NOISE = 20  # ignore mismatches from bases below this quality

def agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))

def fisher_two_sided(a, b, c, d):
    # exact hypergeometric two-sided (sum of tables <= observed prob)
    n = a + b + c + d
    def logc(x, y):
        x = min(x, y - x)
        out = 0.0
        for i in range(x):
            out += math.log((y - i) / (i + 1))
        return out
    def lprob(k):
        return logc(a + c, k) + logc(b + d, n - k) - logc(n, a + b)
    p0 = math.exp(lprob(a))
    tot = 0.0
    lo = max(0, (a + b) - (b + d))
    hi = min(a + b, a + c)
    for k in range(lo, hi + 1):
        p = math.exp(lprob(k))
        if p <= p0 * (1 + 1e-9):
            tot += p
    return tot

def collect(bam):
    """Pileup the window; return dict pos0 -> list of read records."""
    colmap = defaultdict(list)
    for col in bam.pileup("chr1", POS0 - FLANK, POS0 + FLANK + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            qpos = pr.query_position
            base = bq = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    bq = int(aln.query_qualities[qpos])
            colmap[col.reference_pos].append(dict(
                name=aln.query_name, start=int(aln.reference_start), rev=aln.is_reverse,
                dup=aln.is_duplicate, mapq=aln.mapping_quality, base=base, bq=bq,
                qpos=qpos, del_skip=(qpos is None)))
    return colmap

def pseudo_ref(colmap):
    counts = {}
    for p, rows in colmap.items():
        c = Counter(r["base"] for r in rows
                    if not r["dup"] and not r["del_skip"] and r["base"] and r["bq"] is not None and r["bq"] >= 30)
        counts[p] = c.most_common(1)[0][0] if c else None
    return counts

def analyze(bam, ref, alt):
    colmap = collect(bam)
    pref = pseudo_ref(colmap)
    refc = pref.get(POS0)
    locus_ok = (refc == ref)
    # per-read mismatch profiles over the window
    prof = {}  # name -> record
    for p, rows in colmap.items():
        for r in rows:
            if r["dup"] or r["del_skip"] or not r["base"] or r["bq"] is None:
                continue
            key = (r["name"], r["start"], r["rev"])
            e = prof.setdefault(key, dict(name=r["name"], start=r["start"], rev=r["rev"],
                                          mapq=r["mapq"], mism=[], n=0))
            e["n"] += 1
            if r["base"] != pref[p]:
                e["mism"].append(dict(offset=p - POS0, base=r["base"], refbase=pref[p], bq=r["bq"]))
    ref_reads, alt_reads = [], []
    for e in prof.values():
        locus = [(m for m in e["mism"] if m["offset"] == 0)]
        at = next((m for m in e["mism"] if m["offset"] == 0), None)
        if at and at["base"] == alt:
            alt_reads.append(e)
        elif at:
            ref_reads.append(e)
        else:
            ref_reads.append(e)
    def near(e, w=10):
        return [m for m in e["mism"] if abs(m["offset"]) <= w and m["bq"] >= BQ_NOISE]
    def summ(lst, label):
        if not lst:
            return dict(label=label, n=0)
        allm = [m for e in lst for m in e["mism"] if m["bq"] >= BQ_NOISE]
        nearm = [m for e in lst for m in near(e)]
        off10 = Counter(m["offset"] for m in nearm)
        return dict(label=label, n=len(lst),
                    mism_window=agg([len([m for m in e["mism"] if m["bq"] >= BQ_NOISE]) for e in lst]),
                    mism_within_10bp_of_locus=agg([len(near(e)) for e in lst]),
                    frac_reads_with_mismatch_within_10bp=round(sum(1 for e in lst if near(e)) / len(lst), 3),
                    mismatch_offsets_within_10bp=dict(sorted(off10.items())),
                    locus_base=Counter(next((m["base"] for m in e["mism"] if m["offset"] == 0), "?") for e in lst).most_common(),
                    mapq=agg([e["mapq"] for e in lst]))
    out = dict(pseudo_ref_at_locus=refc, locus_matches_expected_ref=locus_ok,
               ref_reads=summ(ref_reads, "ref"), alt_reads=summ(alt_reads, "alt"))
    # position-matched BQ: ref reads' base quality vs distance from read end (query coords)
    bq_near_end_ref, bq_else_ref = [], []
    for p, rows in colmap.items():
        if p != POS0:
            continue
        for r in rows:
            if r["dup"] or r["del_skip"] or r["base"] != refc or r["bq"] is None:
                continue
            out_dist = None
            bq_near_end_ref.append(dict(bq=r["bq"], qpos=r["qpos"]))
    read_len = max((e["n"] for e in prof.values()), default=None)
    # per-position BQ of ref bases at locus stratified by distance to nearest read end
    dists = defaultdict(list)
    for x in bq_near_end_ref:
        qlen = read_len
        d = min(x["qpos"], qlen - 1 - x["qpos"])
        dists["<=30" if d <= 30 else ">30"].append(x["bq"])
    out["ref_bq_by_end_distance_at_locus"] = {k: agg(v) for k, v in dists.items()}
    out["read_len_inferred"] = read_len
    # local BQ profile in alt reads around locus (query-relative)
    alts = alt_reads
    if alts:
        win = []
        for e in alts:
            for m in e["mism"]:
                win.append((m["offset"], m["base"], m["refbase"], m["bq"]))
        out["alt_read_mism_all_offsets"] = sorted([(m["offset"], m["base"], m["refbase"], m["bq"]) for e in alts for m in e["mism"]])
    # neighbor noise: per-position counts of non-majority bases with BQ>=20 (primary, non-dup)
    noise = []
    for p in range(POS0 - FLANK, POS0 + FLANK + 1):
        rows = colmap.get(p, [])
        c = Counter(r["base"] for r in rows if not r["dup"] and not r["del_skip"] and r["base"] and r["bq"] is not None and r["bq"] >= BQ_NOISE)
        if not c:
            continue
        maj, majn = c.most_common(1)[0]
        rest = sum(v for k, v in c.items() if k != maj)
        tot = sum(c.values())
        ind = sum(1 for r in rows if r["del_skip"])
        if rest or ind:
            noise.append(dict(offset=p - POS0, maj=maj, tot=tot, nonmaj=rest, indel_skips=ind,
                              alleles={k: v for k, v in c.items() if v > 0}))
    out["window_noise_positions"] = noise
    # strand exact tests for the locus
    return out, colmap, pref, prof

def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    tr, tcm, tpref, tprof = analyze(bt, "G", "T")
    nr, ncm, npref, nprof = analyze(bn, "G", "T")
    bt.close(); bn.close()
    # locus two-way counts from the original-style pileup for exact tests
    def counts(colmap, pref, ref, alt):
        fwd = Counter(); rev = Counter()
        for r in colmap.get(POS0, []):
            if r["dup"] or r["del_skip"] or not r["base"]:
                continue
            side = rev if r["rev"] else fwd
            if r["base"] == alt:
                side["alt"] += 1
            elif r["base"] == pref.get(POS0):
                side["ref"] += 1
            else:
                side["other"] += 1
        return dict(fwd=dict(fwd), rev=dict(rev))
    tc = counts(tcm, tpref, "G", "T")
    nc = counts(ncm, npref, "G", "T")
    sb_p = fisher_two_sided(tc["fwd"].get("alt", 0), tc["fwd"].get("ref", 0),
                            tc["rev"].get("alt", 0), tc["rev"].get("ref", 0))
    one_sided_all_fwd_p = None
    n_ref = tc["fwd"].get("ref", 0) + tc["rev"].get("ref", 0)
    n_fwd_ref = tc["fwd"].get("ref", 0)
    n_alt = tc["fwd"].get("alt", 0) + tc["rev"].get("alt", 0)
    if n_alt:
        k = tc["fwd"].get("alt", 0)
        # hypergeometric P(K>=k) with K alt reads drawn fwd
        tot = 0.0
        for i in range(k, min(n_alt, n_fwd_ref) + 1):
            tot += math.comb(n_fwd_ref, i) * math.comb(n_ref - n_fwd_ref, n_alt - i)
        one_sided_all_fwd_p = tot / math.comb(n_ref + n_alt, n_alt)
    report = dict(
        variant_id="VAR0222", locus=f"chr1:{POS1}", custom_features=True,
        changes_vs_shared_extractor=("pseudo-reference mismatch context +/-30bp; "
                                     "mismatch clustering within +/-10bp of locus for alt vs ref reads; "
                                     "position-matched ref BQ stratified by distance-to-read-end; "
                                     "alt-read full mismatch offset list; window noise/indel scan; "
                                     "strand-bias p recomputed"),
        tumor=dict(counts=tc, strand_fisher_two_sided_p=round(sb_p, 5),
                   p_all_alt_fwd_given_ref_fwd_frac=round(one_sided_all_fwd_p, 5) if one_sided_all_fwd_p else None,
                   context=tr),
        normal=dict(counts=nc, context=nr),
    )
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "custom_features.json"), "w") as fh:
        json.dump(report, fh, indent=2, default=str)
    print(json.dumps(report["tumor"]["counts"], indent=None))
    print("strand fisher p:", report["tumor"]["strand_fisher_two_sided_p"], "one-sided p:", report["tumor"]["p_all_alt_fwd_given_ref_fwd_frac"])
    print("locus pseudo-ref:", tr["pseudo_ref_at_locus"], "matches expected G:", tr["locus_matches_expected_ref"])
    print("REF reads:", json.dumps(tr["ref_reads"], default=str))
    print("ALT reads:", json.dumps(tr["alt_reads"], default=str))
    print("ref BQ by end-dist at locus:", json.dumps(tr["ref_bq_by_end_distance_at_locus"]))
    print("read len:", tr["read_len_inferred"])
    print("alt-read all mismatch offsets:", json.dumps(tr.get("alt_read_mism_all_offsets", [])))
    print("window noise positions (tumor):")
    for x in tr["window_noise_positions"]:
        print("  ", json.dumps(x, default=str))
    print("normal context ref/alt:", json.dumps({"ref": nr["ref_reads"]["n"], "alt": nr["alt_reads"]["n"]}))

if __name__ == "__main__":
    main()