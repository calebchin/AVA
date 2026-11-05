#!/usr/bin/env python
"""Custom read-level follow-up for VAR0338 (chr7:97951035 T>C).
Private companion to the shared extractor. Adds:
  - REF-read baselines: NM distribution, end-distance distribution (frac within
    30/10bp of read end), MAPQ<30 fraction, read lengths — so alt-read statistics
    have a comparable background.
  - Per-read neighborhood profile: every mismatch vs reference within +/-50bp of
    the site, for ALT reads and REF reads, to see whether alt reads carry a local
    cluster of errors (misalignment/damage) or are clean.
Reads only the two alignment files via the bam_access helper. No labels.
"""
import json, statistics as st
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr7", 97951035, "T", "C"
POS0 = POS1 - 1
WIN = 50

def softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)

def collect(bam):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = bq = end_dist = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    bq = int(aln.query_qualities[qpos])
                qlen = aln.query_length or len(aln.query_sequence)
                end_dist = min(qpos, qlen - 1 - qpos)
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            out.append(dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                            rev=bool(aln.is_reverse), end_dist=end_dist, nm=nm,
                            sc=softclip_len(aln), start=int(aln.reference_start),
                            rlen=(aln.query_length or len(aln.query_sequence)),
                            aln=aln, qpos=qpos))
    return out

def agg(v):
    v = [x for x in v if x is not None]
    if not v:
        return None
    return dict(n=len(v), mean=round(float(st.mean(v)), 3), median=round(float(st.median(v)), 3),
                min=float(min(v)), max=float(max(v)))

def main():
    rep = {}
    for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        # No reference FASTA is exposed by bam_access; use each read's MD tag
        # (read-only per-read info in the BAM itself) to find its mismatches.
        w0 = POS0 - WIN
        rs = [r for r in collect(bam) if r["base"] is not None]
        ref_r = [r for r in rs if r["base"] == REF]
        alt_r = [r for r in rs if r["base"] == ALT]
        f = {"depth": len(rs)}
        f["ref_nm"] = agg([r["nm"] for r in ref_r])
        f["ref_nm_hist"] = {k: sum(1 for r in ref_r if r["nm"] == k) for k in sorted({r["nm"] for r in ref_r if r["nm"] is not None})}
        f["ref_enddist"] = agg([r["end_dist"] for r in ref_r])
        f["ref_frac_end30"] = round(sum(1 for r in ref_r if (r["end_dist"] is not None and r["end_dist"] <= 30)) / max(1, len(ref_r)), 4)
        f["ref_frac_end10"] = round(sum(1 for r in ref_r if (r["end_dist"] is not None and r["end_dist"] <= 10)) / max(1, len(ref_r)), 4)
        f["ref_mapq_lt30"] = round(sum(1 for r in ref_r if r["mapq"] < 30) / max(1, len(ref_r)), 4)
        f["ref_mapq_hist"] = {k: sum(1 for r in ref_r if r["mapq"] == k) for k in sorted({r["mapq"] for r in ref_r})}
        f["ref_readlen"] = agg([r["rlen"] for r in ref_r])
        f["ref_softclip_frac"] = round(sum(1 for r in ref_r if r["sc"] > 0) / max(1, len(ref_r)), 4)

        nb = []
        for r in rs:
            aln, qpos = r["aln"], r["qpos"]
            if aln is None or qpos is None:
                continue
            mm = []
            try:
                mdv = aln.get_tag("MD")
            except KeyError:
                mdv = None
            if mdv:
                # parse MD: walk ref position, emit mismatches (bases) and deletions (^N)
                ref0 = aln.reference_start
                i = 0
                num = ""
                while i < len(mdv):
                    c = mdv[i]
                    if c.isdigit():
                        num += c; i += 1; continue
                    if c == "^":
                        j = i + 1
                        delseq = ""
                        while j < len(mdv) and mdv[j].isalpha():
                            delseq += mdv[j]; j += 1
                        ref0 += int(num or 0) + len(delseq)
                        num = ""; i = j
                        mm.append(dict(gp=ref0 + 1 - len(delseq), ref=delseq, alt="DELETE",
                                       bq=None, off=ref0 - POS0 - len(delseq), qpos=None))
                        continue
                    # single mismatched base
                    ref0 += int(num or 0); num = ""
                    pairs = aln.get_aligned_pairs(matches_only=True)
                    qp = dict((p[1], p[0]) for p in pairs).get(ref0)
                    # qp here is qpos given ref0; pysam pairs are (qpos, refpos)
                    mm.append(dict(gp=ref0 + 1, ref=c.upper(), alt=None,
                                   bq=None, off=ref0 - POS0, qpos=None))
                    ref0 += 1; i += 1
                # fill query base/BQ for mismatch entries inside window
                pairs = aln.get_aligned_pairs(matches_only=True)
                r2q = dict((p[1], p[0]) for p in pairs)
                for m in mm:
                    q = r2q.get(m["gp"] - 1)
                    if q is not None and aln.query_sequence is not None:
                        m["alt"] = aln.query_sequence[q].upper()
                        m["bq"] = int(aln.query_qualities[q]) if aln.query_qualities else None
                        m["qpos"] = q
                mm = [m for m in mm if w0 <= (m["gp"] - 1) <= POS0 + WIN]
            mm_clean = [m for m in mm if not (m["alt"] == "DELETE")]
            nb.append(dict(kind=("ALT" if r["base"] == ALT else "REF"),
                           strand=("-" if r["rev"] else "+"), mapq=r["mapq"], nm=r["nm"],
                           end_dist=r["end_dist"], site_bq=r["bq"], sc=r["sc"],
                           rlen=r["rlen"], start=r["start"],
                           n_mm_window=len(mm_clean), mismatches=mm_clean[:25]))
        f["n_ref_reads_with_mm_in_window"] = sum(1 for x in nb if x["kind"] == "REF" and x["n_mm_window"] > 0)
        f["ref_mm_window_hist"] = {k: sum(1 for x in nb if x["kind"] == "REF" and x["n_mm_window"] == k)
                                   for k in sorted({x["n_mm_window"] for x in nb if x["kind"] == "REF"})}
        stray = {}
        for x in nb:
            for m in x["mismatches"]:
                key = (m["gp"], m["ref"])
                stray.setdefault(str(m["gp"]), {"ref": m["ref"], "alts": set(), "n": 0})
                stray[str(m["gp"])]["alts"].add(m["alt"])
                stray[str(m["gp"])]["n"] += 1
        f["n_stray_sites_window"] = len(stray)
        f["stray_sites"] = {k: dict(v, alts=sorted(v["alts"])) for k, v in sorted(stray.items(), key=lambda kv: -kv[1]["n"])[:20]}
        f["alt_reads_full"] = [x for x in nb if x["kind"] == "ALT"]
        rep[label] = f
        bam.close()

    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0338/extra_features.json", "w") as fh:
        json.dump(rep, fh, indent=2, default=str)
    for label in rep:
        r = rep[label]
        print(f"== {label} ==")
        for k in ("depth", "ref_nm", "ref_nm_hist", "ref_enddist", "ref_frac_end30", "ref_frac_end10",
                  "ref_mapq_lt30", "ref_readlen", "ref_softclip_frac", "n_ref_reads_with_mm_in_window",
                  "ref_mm_window_hist", "n_stray_sites_window"):
            print(f"  {k}: {r.get(k)}")
        print(f"  stray_sites(top): {r.get('stray_sites')}\n")
        for x in r["alt_reads_full"]:
            print(f"  ALT read: strand={x['strand']} mapq={x['mapq']} nm={x['nm']} end_dist={x['end_dist']} siteBQ={x['site_bq']} sc={x['sc']} rlen={x['rlen']} start={x['start']} n_mm_window={x['n_mm_window']}")
            for m in x["mismatches"]:
                print(f"      mm@{m['gp']} (off {m['off']:+d}) {m['ref']}>{m['alt']} BQ={m['bq']}")
        print()

if __name__ == "__main__":
    main()