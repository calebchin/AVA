#!/usr/bin/env python
"""VAR0098 modified extractor (--copy of scripts/extract_pileup_features.py).
Changes vs the shared script (all additive, base features kept):
  1. per-read table now spans ALL primary reads at the site (ref AND alt), and
     adds MAPQ, NM, qname-fragment grouping, mate info and read length.
  2. fragment identity: groups alt reads by (qname stem) to test whether the
     two same-start NORMAL alt reads are a single fragment's pair.
  3. MAPQ-stratified alt support (MQ>=20 vs MQ<20) with matching ref counts.
  4. neighbor context: mismatches vs reference in a +/-5bp window around the
     locus computed from the consensus of primary reads, to spot a divergent-
     haplotype / paralog block that could explain low-MQ alt reads.
  5. exact per-read query offsets (left/right) for end-clustering detail.
Reads only the two alignment files via bam_access; no labels, no web.
"""
import argparse, json, os, sys, statistics as st, collections
import pysam
import scipy.stats
from scipy.stats import fisher_exact
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

FLANK = 5  # bp of mismatch-context computed either side of the locus


def softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def qname_stem(qn):
    # strip Illumina mate suffix (#0 / /1 / /2) so a pair shares the stem
    qn = qn.split(" ")[0]
    if "/" in qn and qn.rsplit("/", 1)[-1] in ("1", "2"):
        qn = qn.rsplit("/", 1)[0]
    return qn


def fetch_site(bam, chrom, pos0, span=FLANK):
    """primary reads overlapping [pos0-span, pos0+span] with per-base detail."""
    out = []
    for aln in bam.fetch(chrom, pos0 - span, pos0 + span + 1):
        if aln.is_unmapped:
            continue
        if aln.cigartuples is None:
            continue
        # map reference offset -> (offset, read idx, deletion len)
        refpos = []
        rp = aln.reference_start
        qp = 0
        del_at = {}
        for op, l in aln.cigartuples:
            if op in (0, 7, 8):            # M / = / X
                refpos.append((rp, qp, l))
                rp += l; qp += l
            elif op == 1:                  # I
                qp += l
            elif op == 2 or op == 3:       # D / N
                del_at[rp] = l
                rp += l
            elif op == 4 or op == 5:       # S / H
                qp += l
        out.append((aln, refpos, del_at))
    return out


def profile(bam, chrom, pos1, ref, alt):
    pos0 = pos1 - 1
    ref_u, alt_u = ref.upper(), alt.upper()
    covers = fetch_site(bam, chrom, pos0)
    reads = []
    for aln, refpos, del_at in covers:
        if pos0 not in del_at:
            base = bq = None
            qn_mate = bool(aln.is_paired)
            for (rp, qp, l) in refpos:
                if rp <= pos0 < rp + l:
                    off = pos0 - rp
                    if aln.query_sequence is not None:
                        base = aln.query_sequence[qp + off].upper()
                    bq = None
                    if aln.query_qualities is not None:
                        iq = aln.query_qualities
                        bqq = int(iq[qp + off])
                        bq = bqq
                    break
            else:
                continue
            if base is None:
                continue
        else:
            # deletion spans the locus: record as del
            base = "*"; bq = None
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            nm = None
        qlen = aln.query_length or (len(aln.query_sequence) if aln.query_sequence else None)
        # query offset of the locus
        qoff = None
        if base is not None and base != "*":
            for (rp, qp, l) in refpos:
                if rp <= pos0 < rp + l:
                    qoff = qp + (pos0 - rp)
                    break
        end_dist = None
        if qoff is not None and qlen:
            end_dist = min(qoff, qlen - 1 - qoff)
        reads.append(dict(
            qname=aln.query_name, base=base, bq=bq, mapq=int(aln.mapping_quality),
            strand=("-" if aln.is_reverse else "+"), nm=nm,
            softclip=softclip_len(aln), dup=bool(aln.is_duplicate),
            sec=bool(aln.is_secondary), supp=bool(aln.is_supplementary),
            qcfail=bool(aln.is_qcfail), proper=bool(aln.is_proper_pair),
            ref_start=int(aln.reference_start), frag=qname_stem(aln.query_name),
            readlen=qlen, end_dist=end_dist, qoff=qoff,
            mate_same_frag=None))
    prim = [r for r in reads if not (r["sec"] or r["supp"] or r["dup"] or r["qcfail"])]
    ref_r = [r for r in prim if r["base"] == ref_u]
    alt_r = [r for r in prim if r["base"] == alt_u]
    n_ref, n_alt = len(ref_r), len(alt_r)
    vaf = round(n_alt / (n_ref + n_alt), 4) if (n_ref + n_alt) else None

    # mate/fragment grouping over ALL primary reads at the locus
    frags = collections.defaultdict(list)
    for r in prim:
        frags[r["frag"]].append(r)
    frag_summary = {f: [r["base"] for r in v] for f, v in frags.items() if len(v) > 1}
    alt_frag_names = {r["frag"] for r in alt_r}
    multi_read_frags_alt = {f: [r["base"] for r in frags[f]] for f in alt_frag_names if len(frags[f]) > 1}

    # MQ strata
    def strata(rs):
        hi = [r for r in rs if r["mapq"] >= 20]
        lo = [r for r in rs if r["mapq"] < 20]
        return dict(hi=dict(ref=len([r for r in hi if r["base"] == ref_u]),
                            alt=len([r for r in hi if r["base"] == alt_u])),
                    lo=dict(ref=len([r for r in lo if r["base"] == ref_u]),
                            alt=len([r for r in lo if r["base"] == alt_u])))
    mq_strata = strata(prim)

    # mismatch context around locus: consensus of high-quality primary bases
    context = {}
    for dp in range(pos0 - FLANK, pos0 + FLANK + 1):
        cnt = collections.Counter()
        for aln, refpos, del_at in covers:
            if dp in del_at:
                cnt["del"] += 1
                continue
            for (rp, qp, l) in refpos:
                if rp <= dp < rp + l:
                    if aln.query_sequence:
                        b = aln.query_sequence[qp + dp - rp].upper()
                        q = aln.query_qualities[qp + dp - rp] if aln.query_qualities else None
                        if q is None or q >= 25:
                            cnt[b] += 1
                    break
        context[dp - pos0] = dict(cnt)
    return dict(
        primary_depth=n_ref + n_alt, ref_count=n_ref, alt_count=n_alt, vaf=vaf,
        mq_strata=mq_strata,
        alt_frags=[(r["frag"], r["mapq"], r["bq"], r["strand"], r["nm"], r["end_dist"]) for r in alt_r],
        alt_frag_count=len(alt_frag_names),
        alt_frag_multi=multi_read_frags_alt,
        pair_sharing_alt_frag=frag_summary,
        context=context,
        mapq_dist=collections.Counter(r["mapq"] for r in prim),
        read_reads_table=[dict(base=r["base"], mapq=r["mapq"], bq=r["bq"], strand=r["strand"],
                               nm=r["nm"], softclip=r["softclip"], end_dist=r["end_dist"],
                               readlen=r["readlen"], frag=r["frag"], ref_start=r["ref_start"])
                          for r in sorted(prim, key=lambda x: (-x["mapq"]))])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True); ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True); ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True); ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()
    rep = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}")
    bt = bam_access.open_tumor()
    rep["tumor_custom"] = profile(bt, a.chrom, a.pos, a.ref, a.alt); bt.close()
    bn = bam_access.open_normal()
    rep["normal_custom"] = profile(bn, a.chrom, a.pos, a.ref, a.alt); bn.close()
    with open(a.out, "w") as fh:
        json.dump(rep, fh, indent=2)
    for tag in ("tumor_custom", "normal_custom"):
        s = rep[tag]
        print(f"== {tag}: depth={s['primary_depth']} ref={s['ref_count']} alt={s['alt_count']} vaf={s['vaf']}")
        print(f"   mq_strata={s['mq_strata']}")
        print(f"   alt_frag_count={s['alt_frag_count']}  alt_frag_multi={s['alt_frag_multi']}")
        print(f"   pair_sharing_alt_frag={s['pair_sharing_alt_frag']}")
        print(f"   mapq_dist={dict(s['mapq_dist'])}")
        c = s["context"]
        print("   context(refpos -> base counts):")
        for k in sorted(c, key=lambda x: int(x)):
            print(f"     {int(k):+d}: {dict(c[k])}")
        print("   reads (mapq desc, first 80):")
        for r in s["read_reads_table"][:80]:
            print("     ", r)


if __name__ == "__main__":
    main()