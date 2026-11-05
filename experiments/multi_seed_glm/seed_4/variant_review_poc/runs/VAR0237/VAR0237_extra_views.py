#!/usr/bin/env python
"""Extra read-level views for VAR0237 chr20:29359345 G>T.

Custom analysis (my own copy-file view; shared extractor unmodified):
  A. ref-read NM / MQ baselines at the site (is NM~3-4 on alt reads unusual? is low MQ regional?)
  B. alt-read fragment/mate detail (are the 6 alt reads truly independent fragments?)
  C. normal NM/MQ baseline (regional mappability control)
  D. per-alt-read full detail: sequence identity at locus, cigar indels, NM
  E. neighborhood alt-base scan +-60bp in tumor & normal (local false-base clustering)
"""
import sys, json, collections
import statistics as st
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr20", 29359345
POS0 = POS1 - 1
REF, ALT = "G", "T"


def primary(aln):
    return not (aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail)


def site_reads(bam, pos0):
    out = []
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if not primary(a):
                continue
            qpos = pr.query_position
            base = a.query_sequence[qpos].upper() if (qpos is not None and a.query_sequence) else None
            bq = int(a.query_qualities[qpos]) if (qpos is not None and a.query_qualities is not None) else None
            try:
                nm = int(a.get_tag("NM"))
            except KeyError:
                nm = None
            cig = a.cigartuples or []
            out.append(dict(
                base=base, bq=bq, mapq=int(a.mapping_quality), is_rev=a.is_reverse,
                nm=nm, softclip=sum(l for op, l in cig if op == 4),
                indels=sum(l for op, l in cig if op in (1, 2)),
                ref_start=int(a.reference_start), mate_start=int(a.next_reference_start),
                insert=abs(a.template_length or 0), qname=a.query_name,
                proper=a.is_proper_pair))
    return out


def agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3), median=float(st.median(vals)),
                min=float(min(vals)), max=float(max(vals)))


def report(tag, reads):
    ref = [r for r in reads if r["base"] == REF]
    alt = [r for r in reads if r["base"] == ALT]
    by_nm = collections.Counter(r["nm"] for r in ref)
    mq0_ref = sum(1 for r in ref if r["mapq"] == 0)
    mq_lt20_ref = sum(1 for r in ref if r["mapq"] < 20)
    print(f"== {tag}: n={len(reads)} ref={len(ref)} alt={len(alt)}")
    print(f"   ref NM dist: {dict(sorted(by_nm.items(), key=lambda kv: (kv[0] is None, kv[0])))}")
    print(f"   ref NM agg: {agg([r['nm'] for r in ref])}  ref MQ agg: {agg([r['mapq'] for r in ref])}")
    print(f"   ref MQ0={mq0_ref}  ref MQ<20={mq_lt20_ref}")
    print(f"   ref softclip agg: {agg([r['softclip'] for r in ref])}  ref indel agg: {agg([r['indels'] for r in ref])}")
    print(f"   ALT reads ({len(alt)}):")
    for r in alt:
        print(f"     {r['qname']} strand={'-' if r['is_rev'] else '+'} bq={r['bq']} mq={r['mapq']} "
              f"nm={r['nm']} sc={r['softclip']} indel={r['indels']} start={r['ref_start']} "
              f"mate={r['mate_start']} ins={r['insert']} fwd_mate={'?' }" )
    # fragments: pair up by qname
    qnames = collections.Counter(r["qname"] for r in alt)
    print(f"   distinct alt qnames: {len(qnames)} = {len(alt)} reads" if len(qnames) == len(alt) else
          f"   WARNING alt qnames repeat (mates?): {dict(qnames)}")
    # mate start positions of alt reads -> how many distinct fragments
    print(f"   distinct alt mate_starts: {sorted(set(r['mate_start'] for r in alt))}")
    print(f"   ref mate starts sample: {sorted(set(r['mate_start'] for r in ref))[:20]}")
    # alt MQ vs ref MQ comparison stats
    print(f"   ref strand fwd/rev: {sum(1 for r in ref if not r['is_rev'])}/{sum(1 for r in ref if r['is_rev'])}")
    return ref, alt


def neighbors(bam, tag, span=60):
    """Count non-reference bases across a +-bp window at this site in this sample."""
    counts = {}
    for col in bam.pileup(CHROM, POS0 - span, POS0 + span + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        c = collections.Counter()
        for pr in col.pileups:
            a = pr.alignment
            if not primary(a) or pr.query_position is None or a.query_sequence is None:
                continue
            c[a.query_sequence[pr.query_position].upper()] += 1
        counts[p + 1] = c
    # report any position (outside the locus) where some base other than the
    # consensus exceeds 15% of the pileup -> local clustering of false bases
    flagged = []
    for p, c in sorted(counts.items()):
        tot = sum(c.values())
        if not tot:
            continue
        top_base, top_n = c.most_common(1)[0]
        for b, n in c.most_common():
            if b == top_base or n == 0:
                continue
            frac = n / tot
            if frac >= 0.15:
                flagged.append((p, b, n, tot, round(frac, 3)))
    print(f"== {tag} neighborhood scan +-{span}bp: positions with a minority base >=15% of pileup:")
    for row in flagged:
        print(f"     pos={row[0]} base={row[1]} count={row[2]} depth={row[3]} frac={row[4]}")
    if LOCUS not in flagged and POS1 not in flagged:
        print("     (locus itself not listed?)")
    return flagged


LOCUS = POS1

def main():
    bt, bn = bam_access.open_tumor(), bam_access.open_normal()
    t_reads = site_reads(bt, POS0)
    n_reads = site_reads(bn, POS0)
    tr, ta = report("TUMOR site", t_reads)
    nr, na = report("NORMAL site", n_reads)
    neighbors(bt, "TUMOR")
    neighbors(bn, "NORMAL")
    bt.close(); bn.close()

    json.dump(dict(
        tumor_ref_nm=[r["nm"] for r in tr],
        tumor_ref_mq=[r["mapq"] for r in tr],
        tumor_alt_table=[{k: r[k] for k in ("qname", "base", "bq", "mapq", "nm", "softclip",
                                            "indels", "ref_start", "mate_start", "insert",
                                            "is_rev", "proper")} for r in ta],
        normal_ref_nm=[r["nm"] for r in nr],
        normal_ref_mq=[r["mapq"] for r in nr],
    ), open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0237/extra_views.json", "w"), indent=2)


if __name__ == "__main__":
    main()