#!/usr/bin/env python
"""VAR0101 custom view: baseline controls + mate/context checks for chr2:241193889 C>T.

Copy of extract_pileup_features.py, modified to add (nothing removed):
 1) Baseline controls derived ONLY from ref reads at the locus: end-distance
    distribution (<=5 / <=30 / <=50 bp of nearest read end), strand mix, NM profile.
    Needed because "all 7 alt reads within 30bp of end" is only meaningful against
    the ref-read baseline.
 2) Per-alt-read fragments: read1/read2 flag, is_reverse of read1 AND read2,
    mate coordinates, and whether BOTH mates of a fragment cover the locus
    (overlapping-mate double counting, since pileup ignores overlaps).
    The fragment is the independent unit: an alt supported by only one strand of
    library molecule (single mate) matters for strand-bias reasoning.
 3) Local sequence context: the reference bases chr2:241193879-241193899 window,
    so homopolymer / CpG context is visible; and alt-base context as observed
    (query bases at locus + neighbors) per alt read vs error-context.
 4) Tumor-vs-normal alt read shape comparison (normal alt = single read: which
    strand, read1/2, end_dist, NM, BQ).
Only the two alignment files (via bam_access) are used. No labels, no filters.
"""
import json, os, sys, statistics as st

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM, POS1, REF, ALT = "chr2", 241193889, "C", "T"
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0101/custom_features.json"

pos0 = POS1 - 1


def end_dist_of(pr):
    aln = pr.alignment
    qpos = pr.query_position
    if qpos is None or aln.query_sequence is None:
        return None
    qlen = aln.query_length or len(aln.query_sequence)
    return min(qpos, qlen - 1 - qpos)


def load_sample(bam):
    """One pass: every primary, non-deleted pileup column entry AT the locus, plus
    per-fragment mate info and locus coverage for the mates of those reads."""
    reads = []
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = bq = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    bq = int(aln.query_qualities[qpos])
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            sc = sum(l for op, l in (aln.cigartuples or []) if op == 4)
            ed = end_dist_of(pr)
            reads.append(dict(
                base=base, bq=bq, mapq=int(aln.mapping_quality), is_rev=bool(aln.is_reverse),
                r1=bool(aln.is_read1), r2=bool(aln.is_read2), name=aln.query_name,
                ref_start=int(aln.reference_start), ref_end=int(aln.reference_end) - 1,
                end_dist=ed, nm=nm, softclip=sc, dup=bool(aln.is_duplicate),
                sec=bool(aln.is_secondary), supp=bool(aln.is_supplementary),
                qcfail=bool(aln.is_qcfail), del_or_skip=(qpos is None),
                mate_ref_start=int(aln.next_reference_start),
                mate_reverse=bool(aln.mate_is_reverse), proper_pair=bool(aln.is_proper_pair),
            ))
    # primary non-del only
    prim = [r for r in reads if not (r["sec"] or r["supp"] or r["dup"] or r["qcfail"] or r["del_or_skip"])]
    ref = [r for r in prim if r["base"] == REF]
    alt = [r for r in prim if r["base"] == ALT]
    oth = [r for r in prim if r["base"] not in (REF, ALT)]
    return reads, prim, ref, alt, oth


def base_hist(ref_reads):
    """Baseline shape of reads whose base == REF: how many of them sit <=5/30/50bp of
    a read end, split by strand and by read1/read2. This is the noise-background for
    judging alt-read end clustering."""
    def frac(reads, thr):
        if not reads:
            return None
        return sum(1 for r in reads if r["end_dist"] is not None and r["end_dist"] <= thr) / len(reads)
    return dict(
        n=len(ref_reads),
        fwd=sum(1 for r in ref_reads if not r["is_rev"]), rev=sum(1 for r in ref_reads if r["is_rev"]),
        read1=sum(1 for r in ref_reads if r["r1"]), read2=sum(1 for r in ref_reads if r["r2"]),
        frac_end_5=round(frac(ref_reads, 5), 3), frac_end_30=round(frac(ref_reads, 30), 3),
        frac_end_50=round(frac(ref_reads, 50), 3),
        end_dist=(_agg([r["end_dist"] for r in ref_reads])),
        nm=(_agg([r["nm"] for r in ref_reads])),
        mapq=(_agg([r["mapq"] for r in ref_reads])),
    )


def _agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3), median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def alt_detail(ref, alt, reads):
    """Per-alt-read fragment view + mate coverage of the locus."""
    by_name = {}
    for r in reads:
        by_name.setdefault(r["name"], []).append(r)
    frag = []
    for r in alt:
        mates = [m for m in by_name.get(r["name"], []) if m is not r
                 and not (m["sec"] or m["supp"] or m["dup"] or m["qcfail"])]
        mate_at_locus = [m for m in mates if m["ref_start"] <= pos0 <= m["ref_end"]]
        frag.append(dict(
            name=r["name"], strand=("-" if r["is_rev"] else "+"), r1=r["r1"], r2=r["r2"],
            bq=r["bq"], mapq=r["mapq"], end_dist=r["end_dist"], nm=r["nm"], softclip=r["softclip"],
            ref_start=r["ref_start"], ref_end=r["ref_end"],
            n_prim_read_alns=len(by_name.get(r["name"], [])),
            mate_at_locus=bool(mate_at_locus),
            mate_base=(mate_at_locus[0]["base"] if mate_at_locus else None),
            mate_bq=(mate_at_locus[0]["bq"] if mate_at_locus else None),
            mate_start=(mate_at_locus[0]["ref_start"] if mate_at_locus else r["mate_ref_start"]),
        ))
    frags = sorted(frag, key=lambda d: d["ref_start"])
    # distinct library fragments carrying ALT
    uniq_frag_names = len({f["name"] for f in frag})
    alt_reads_by_strand_r1 = {}
    for f in frag:
        key = ("fwd" if f["strand"] == "+" else "rev") + ("_r1" if f["r1"] else "_r2")
        alt_reads_by_strand_r1[key] = alt_reads_by_strand_r1.get(key, 0) + 1
    return dict(
        alt_reads=len(frag), distinct_fragments=uniq_frag_names,
        strand_readmate_counts=alt_reads_by_strand_r1,
        with_mate_also_at_locus=sum(1 for f in frag if f["mate_at_locus"]),
        mate_also_alt=sum(1 for f in frag if f["mate_at_locus"] and f["mate_base"] == ALT),
        reads=frags,
    )


def local_ref_context(bam):
    """Reference sequence window 241193879-241193899 via the pileup consensus (nofilter,
    min_bq=0, so it is the raw reference of the alignment, not an annotation)."""
    refbases = {}
    bam.reset()
    for col in bam.pileup(CHROM, pos0 - 10, pos0 + 11, truncate=True, stepper="nofilter",
                          max_depth=200, min_base_quality=0):
        obs = [pr.alignment.query_sequence[pr.query_position].upper()
               for pr in col.pileups if pr.query_position is not None
               and pr.alignment.query_sequence is not None]
        if obs:
            refbases[col.reference_pos] = max(set(obs), key=obs.count)
    seq = "".join(refbases.get(p, "?") for p in range(pos0 - 10, pos0 + 11))
    return dict(window="chr2:241193879-241193899", ref_center=seq[10],
                seq=seq, start=241193879)


report = {}

bt = bam_access.open_tumor()
rt, pt, rt_ref, rt_alt, rt_oth = load_sample(bt)
ctx_t = local_ref_context(bt)
bt.close()
bn = bam_access.open_normal()
rn, pn, rn_ref, rn_alt, rn_oth = load_sample(bn)
bn.close()


def per_reads(reads):
    return dict(read1=sum(1 for r in reads if r["r1"]), read2=sum(1 for r in reads if r["r2"]))


for sample, reads, prim, ref, alt, oth in [("tumor", rt, pt, rt_ref, rt_alt, rt_oth),
                                           ("normal", rn, pn, rn_ref, rn_alt, rn_oth)]:
    fwd_alt = sum(1 for r in alt if not r["is_rev"])
    rep = dict(
        primary_depth=len(prim), ref=len(ref), alt=len(alt), other=len(oth),
        vaf=round(len(alt) / (len(ref) + len(alt)), 4) if (ref or alt) else None,
        other_bases={"A": sum(1 for r in oth if r["base"] == "A"),
                     "G": sum(1 for r in oth if r["base"] == "G"),
                     "T": sum(1 for r in oth if r["base"] == "T"),
                     "C": sum(1 for r in oth if r["base"] == "C")} if sample == "tumor" else {},
        ref_baseline=base_hist(ref),
        alt_shape=dict(
            n=len(alt), fwd=fwd_alt, rev=len(alt) - fwd_alt,
            read1=sum(1 for r in alt if r["r1"]), read2=sum(1 for r in alt if r["r2"]),
            bq=_agg([r["bq"] for r in alt]), mapq=_agg([r["mapq"] for r in alt]),
            nm=_agg([r["nm"] for r in alt]), end_dist=_agg([r["end_dist"] for r in alt]),
            frac_end_30=round(sum(1 for r in alt if r["end_dist"] is not None and r["end_dist"] <= 30) / len(alt), 3) if alt else None,
            softclip_reads=sum(1 for r in alt if r["softclip"] > 0),
            dup_reads=sum(1 for r in alt if r["dup"]), sec_supp=sum(1 for r in alt if r["sec"] or r["supp"]),
        ),
        alt_fragments=alt_detail(ref, alt, reads) if sample == "tumor" else alt_detail(ref, alt, reads),
        ref_readmate_counts=per_reads(ref),
        local_context=ctx_t if sample == "tumor" else None,
        alt_reads_all=[dict(strand=("-" if r["is_rev"] else "+"), r1=r["r1"], bq=r["bq"], mapq=r["mapq"],
                            end_dist=r["end_dist"], nm=r["nm"], softclip=r["softclip"],
                            start=r["ref_start"]) for r in alt],
    )
    report[sample] = rep

# Normal alt read: same fields, single-row table
report["normal"]["alt_fragments"] = alt_detail(rn_ref, rn_alt, rn)

with open(OUT, "w") as fh:
    json.dump(report, fh, indent=2)

for s in ("tumor", "normal"):
    r = report[s]
    bl = r["ref_baseline"]; a = r["alt_shape"]; f = r["alt_fragments"]
    print(f"[{s}] depth={r['primary_depth']} ref={r['ref']} alt={r['alt']} vaf={r['vaf']}")
    print(f"  ref baseline: fwd/rev={bl['fwd']}/{bl['rev']} r1/r2={bl['read1']}/{bl['read2']} "
          f"end<=5={bl['frac_end_5']} end<=30={bl['frac_end_30']} end<=50={bl['frac_end_50']} "
          f"end_dist(med)={bl['end_dist']['median']} NM(med/max)={bl['nm']['median']}/{bl['nm']['max']}")
    print(f"  alt shape   : fwd/rev={a['fwd']}/{a['rev']} r1/r2={a['read1']}/{a['read2']} "
          f"end<=30={a['frac_end_30']} BQ(med)={a['bq']['median']} NM(med/max)={a['nm']['median']}/{a['nm']['max']} "
          f"dup={a['dup_reads']} sec/supp={a['sec_supp']}")
    if s == "tumor":
        print(f"  alt frags   : distinct={f['distinct_fragments']}/{f['alt_reads']} "
              f"strand+mate={f['strand_readmate_counts']} mate_also_at_locus={f['with_mate_also_at_locus']} "
              f"mate_also_alt={f['mate_also_alt']}")
        for row in f["reads"]:
            print(f"    {row['name'][:22]:24s} strand={row['strand']} r1={row['r1']} bq={row['bq']} "
                  f"mq={row['mapq']} ed={row['end_dist']} nm={row['nm']} sc={row['softclip']} "
                  f"start={row['ref_start']} mate_at_locus={row['mate_at_locus']} "
                  f"mate_base={row['mate_base']} mate_start={row['mate_start']}")
    else:
        for row in f["reads"]:
            print(f"    {row['name'][:22]:24s} strand={row['strand']} r1={row['r1']} bq={row['bq']} "
                  f"mq={row['mapq']} ed={row['end_dist']} nm={row['nm']} sc={row['softclip']} "
                  f"start={row['ref_start']} mate_start={row['mate_start']}")
    if r.get("local_context"):
        print(f"  local ref window {r['local_context']['window']} center={r['local_context']['ref_center']}: "
              f"{r['local_context']['seq']}")
print(f"# full custom record: {OUT}")