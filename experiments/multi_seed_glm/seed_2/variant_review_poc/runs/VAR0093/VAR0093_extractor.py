#!/usr/bin/env python
"""VAR0093 custom extractor (modified copy of extract_pileup_features.py).

Changes vs the shared script:
  - SINGLE pileup pass over a +-30bp window (remote stream cannot rewind), all
    features derived from per-read (base, BQ, ref position) maps:
    * site pileup stats (alt/ref/others, strands, BQ, MQ, NM, dup/secondary)
    * REF-read NM and MQ distributions for comparison
    * per-read mismatch tables for alt reads vs high-quality consensus (are the
      alt reads' extra mismatches systematic/shared = local error motif, or random?)
    * local sequence context +-30bp (homopolymer / repetitive check)
    * flanking-position scan for other low-frequency alt alleles (noise burst check)
  - No verdict emitted.
"""
import argparse, json, os, sys, statistics as st
from collections import Counter, defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

WIN = 30


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", default="chr15")
    ap.add_argument("--pos", type=int, default=24163947)
    ap.add_argument("--ref", default="G")
    ap.add_argument("--alt", default="T")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    pos0 = a.pos - 1
    s0, s1 = pos0 - WIN, pos0 + WIN

    out = {"locus": f"{a.chrom}:{a.pos}", "ref": a.ref, "alt": a.alt, "window_bp": WIN}
    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        per_read = defaultdict(dict)  # (name, tstart, rev) -> {refpos: (base, bq, qpos)}
        meta = {}
        for c in bam.pileup(a.chrom, s0, s1 + 1, truncate=True, stepper="nofilter",
                            max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            rp = c.reference_pos
            if rp is None or rp < s0 or rp > s1:
                continue
            for pr in c.pileups:
                aln = pr.alignment
                if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                    continue
                qpos = pr.query_position
                if qpos is None or aln.query_sequence is None:
                    continue
                base = aln.query_sequence[qpos].upper()
                bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
                key = (aln.query_name, int(aln.reference_start), bool(aln.is_reverse))
                if key not in meta:
                    nm = None
                    try:
                        nm = int(aln.get_tag("NM"))
                    except KeyError:
                        pass
                    meta[key] = dict(mq=int(aln.mapping_quality), nm=nm,
                                     rev=bool(aln.is_reverse), tstart=int(aln.reference_start),
                                     name=aln.query_name)
                per_read[key][rp] = (base, bq, qpos)
        bam.close()

        # ---- site-level stats
        ref_r, alt_r, oth_r = [], [], []
        for key, cols in per_read.items():
            e = cols.get(pos0)
            if not e:
                continue
            r = dict(meta[key]); r["key"] = key; r["base"], r["bq"], r["qpos"] = e
            if r["base"] == a.ref:
                ref_r.append(r)
            elif r["base"] == a.alt:
                alt_r.append(r)
            else:
                oth_r.append(r)

        # ---- consensus over window built ONLY from reads that carry REF at the site
        cons = defaultdict(Counter)
        for key, cols in per_read.items():
            e = cols.get(pos0)
            if not e or e[0] != a.ref or (e[1] is not None and e[1] < 25):
                continue
            for rp, (base, bq, _q) in cols.items():
                if bq is None or bq >= 25:
                    cons[rp][base] += 1
        ctx = {rp: c.most_common(1)[0][0] for rp, c in cons.items() if c}
        seq_l = "".join(ctx.get(p, "?") for p in range(s0, pos0))
        seq_c = ctx.get(pos0, "?")
        seq_r = "".join(ctx.get(p, "?") for p in range(pos0 + 1, s1 + 1))

        # ---- alt-read mismatch tables vs consensus
        alt_tables = []
        for r in alt_r:
            mms = []
            for rp, (base, bq, qpos) in sorted(per_read[r["key"]].items()):
                exp = ctx.get(rp)
                if exp and base != exp and base != a.alt:
                    mms.append(dict(off=rp - pos0, ref_base=exp, seen=base, bq=bq, qpos=qpos))
            alt_tables.append(dict(name=r["name"], tstart=r["tstart"], rev=r["rev"],
                                   mq=r["mq"], nm=r["nm"], qpos_at_site=r["qpos"],
                                   bq_at_site=r["bq"], mismatches_vs_consensus=mms))

        # ---- ref-read NM / MQ distributions (only reads with ref at site)
        ref_nm = [r["nm"] for r in ref_r if r["nm"] is not None]
        ref_mq = [r["mq"] for r in ref_r]
        ref_mq_hist = Counter(ref_mq)

        # ---- flanking positions with >=2 alt-supporting reads (among site-ref reads)
        neighbors = []
        reads_at_site_ref = set(k for k in per_read
                                if per_read[k].get(pos0, (None,))[0] == a.ref)
        for p in range(s0, s1 + 1):
            if p == pos0:
                continue
            n_alt = n_tot = 0
            for k, cols in per_read.items():
                e = cols.get(p)
                if not e:
                    continue
                bq = e[1]
                if bq is not None and bq < 25:
                    continue
                if k in reads_at_site_ref:
                    n_tot += 1
                    if e[0] == a.alt:
                        n_alt += 1
            if n_tot >= 20 and n_alt >= 2:
                neighbors.append(dict(off=p - pos0, pos=p + 1, alt_T=n_alt, of_depth=n_tot))

        ref_nm_c = Counter(ref_nm)
        out[tag] = dict(
            depth=len(ref_r) + len(alt_r) + len(oth_r), ref=len(ref_r), alt=len(alt_r), other=len(oth_r),
            vaf=round(len(alt_r) / (len(ref_r) + len(alt_r)), 4) if (len(ref_r) + len(alt_r)) else None,
            alt_strand_f=sum(1 for r in alt_r if not r["rev"]), alt_strand_r=sum(1 for r in alt_r if r["rev"]),
            alt_BQ=[r["bq"] for r in alt_r], alt_MQ=[r["mq"] for r in alt_r],
            alt_NM=[r["nm"] for r in alt_r], alt_qpos=[r["qpos"] for r in alt_r],
            alt_tstarts=sorted(r["tstart"] for r in alt_r),
            ref_NM_hist=dict(ref_nm_c), ref_NM_mean=round(st.mean(ref_nm), 2) if ref_nm else None,
            ref_MQ_median=st.median(ref_mq) if ref_mq else None,
            ref_MQ_hist=dict(sorted(ref_mq_hist.items(), key=lambda kv: (kv[0] == 0, kv[0]))),
            ref_MQ_le27=sum(1 for m in ref_mq if m <= 27),
            local_context=dict(left=seq_l, center=seq_c + " <-- site", right=seq_r),
            alt_read_mismatch_tables=alt_tables,
            flanking_positions_with_T2plus=neighbors,
        )

    with open(a.out, "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()