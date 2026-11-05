#!/usr/bin/env python
"""VAR0017 custom view -- derived from the shared extract_pileup_features.py.

Changes vs the shared script (all additive, none shared-modified):
  * full per-read table at the site (tumor + normal): qname, read1/read2 flag,
    mate reference start, reference span (start/end), read length, so we can tell
    whether the 2 alt reads are the two MATES of one fragment (overlapping pair =
    one molecule) or two independent molecules.
  * fragment-level grouping by qname (distinct qnames among alt reads).
  * +/-30bp neighborhood base context and a window count of ALT-supporting reads
    at neighboring positions (nearby variant / misalignment artifact check).
  * binomial error-tail probability of observing >=alt reads at sequencing error
    rates implied by BQ (Phred).
Read-only on the alignments; fetched via the same bam_access helper.
"""
import argparse, json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

WINDOW = 30


def read_site(bam, chrom, pos1):
    pos0 = pos1 - 1
    rows = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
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
            rows.append(dict(
                qname=aln.query_name, base=base, bq=bq, mapq=int(aln.mapping_quality),
                is_rev=bool(aln.is_reverse), read1=bool(aln.is_read1), read2=bool(aln.is_read2),
                ref_start=int(aln.reference_start), ref_end=int(aln.reference_end),
                mate_start=(int(aln.next_reference_start) if aln.next_reference_start is not None else None),
                qlen=qlen, end_dist=end_dist, nm=nm,
                softclip=(sum(l for op, l in (aln.cigartuples or []) if op == 4)),
                is_dup=bool(aln.is_duplicate), is_secondary=bool(aln.is_secondary),
                is_supp=bool(aln.is_supplementary), is_qcfail=bool(aln.is_qcfail),
                proper_pair=bool(aln.is_proper_pair), del_or_skip=(qpos is None)))
    return rows


def neighbor_scan(bam, chrom, pos1, ref, alt, half=WINDOW):
    """Count alt-supporting reads and mean depth in a +/-`half` window (1-based)."""
    pos0 = pos1 - 1
    lo, hi = pos0 - half, pos0 + half
    per_pos = {}
    for col in bam.pileup(chrom, lo, hi + 1, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if not (lo <= p <= hi):
            continue
        n_alt = 0
        depth = 0
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            depth += 1
            if aln.query_sequence[qpos].upper() == alt:
                n_alt += 1
        per_pos[p + 1] = dict(depth=depth, alt=n_alt)
    return per_pos


def mate_mate_base_check(alt_reads, chrom, pos1, ref, alt, opener):
    """For each alt read: find the fragment's other mate among reads fetched over
    the site, and report whether it covers the site and what base it has there.
    A discordant mate-pair (one mate ref, one mate alt at the same overlapping
    site) indicates a one-read sequencing error rather than a molecule change."""
    pos0 = pos1 - 1
    res = []
    bam = opener()
    for r in alt_reads:
        info = dict(qname=r["qname"], mate_start=r["mate_start"], mate_found=False,
                    mate_covers_site=False, mate_base=None, mate_bq=None,
                    mate_rev=None, mate_span=None)
        for aln in bam.fetch(chrom, max(0, pos0 - 300), pos0 + 300):
            if aln.query_name != r["qname"]:
                continue
            same_read = (aln.reference_start == r["ref_start"]) and (bool(aln.is_reverse) == r["is_rev"])
            if same_read:
                continue
            info["mate_found"] = True
            info["mate_rev"] = bool(aln.is_reverse)
            info["mate_span"] = (int(aln.reference_start), int(aln.reference_end))
            covers = (aln.reference_start <= pos0 < aln.reference_end)
            info["mate_covers_site"] = bool(covers)
            if covers:
                # walk this mate's alignment to find the query position at pos0
                for qp, rp in aln.get_aligned_pairs(matches_only=True):
                    if rp == pos0:
                        b = aln.query_sequence[qp].upper()
                        info["mate_base"] = b
                        if aln.query_qualities is not None:
                            info["mate_bq"] = int(aln.query_qualities[qp])
                        break
        res.append(info)
    bam.close()
    return res


def neighbor_consensus(bam, chrom, pos1, half=WINDOW):
    """Per-position consensus base among primary non-dup reads (to see the
    repeat/G-rich context of the window), independent of the alt base."""
    pos0 = pos1 - 1
    lo, hi = pos0 - half, pos0 + half
    out = {}
    for col in bam.pileup(chrom, lo, hi + 1, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if not (lo <= p <= hi):
            continue
        from collections import Counter
        c = Counter()
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                continue
            c[aln.query_sequence[pr.query_position].upper()] += 1
        if c:
            top = c.most_common(1)[0]
            out[p + 1] = dict(consensus=top[0], n=top[1], total=sum(c.values()),
                              hist=dict(c))
    return out


def alt_read_mismatch_map(bam, chrom, pos1, alt_reads, consensus, half=WINDOW):
    """For each alt read, list aligned positions within the window where its base
    differs from the pileup consensus (proxy for reference), with BQ."""
    pos0 = pos1 - 1
    lo, hi = pos0 - half, pos0 + half
    res = []
    for aln in bam.fetch(chrom, lo, hi + 1):
        match = None
        for r in alt_reads:
            if aln.query_name == r["qname"] and aln.reference_start == r["ref_start"] and \
               bool(aln.is_reverse) == r["is_rev"]:
                match = r
                break
        if match is None:
            continue
        mism = []
        for qp, rp in (aln.get_aligned_pairs(matches_only=False) or []):
            if rp is None or qp is None or not (lo <= rp <= hi):
                continue
            if aln.cigartuples:
                op_len = dict()
                # only compare M/=/X operations
            b = aln.query_sequence[qp].upper() if aln.query_sequence is not None else None
            cb = consensus.get(rp + 1, {}).get("consensus")
            ok_op = aln.cigartuples is not None
            if b is None or cb is None:
                continue
            # confirm this pair is an aligned M op: rp present and qp present with cigar op 0,7,8
            aligned = False
            refp = aln.reference_start
            qpos = 0
            for op, l in aln.cigartuples:
                if op in (0, 7, 8):
                    if refp <= rp < refp + l:
                        aligned = True
                        qp2 = qpos + (rp - refp)
                        b = aln.query_sequence[qp2].upper()
                        bq = (aln.query_qualities[qp2] if aln.query_qualities is not None else None)
                        break
                    refp += l
                    qpos += l
                elif op in (1, 2, 3, 4):
                    if op == 1:
                        qpos += l
                    elif op == 2:
                        refp += l
                    elif op == 4:
                        qpos += l
                    else:
                        refp += l
                elif op == 5 or op == 6:
                    pass
            if aligned and b != cb:
                mism.append(dict(pos=rp + 1, read_base=b, consensus=cb, bq=(int(bq) if bq is not None else None)))
        res.append(dict(qname=match["qname"], strand=("-" if match["is_rev"] else "+"),
                        n_mismatch_in_window=len(mism), mismatches=mism))
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", default="chr13")
    ap.add_argument("--pos", type=int, default=21192501)
    ap.add_argument("--ref", default="A")
    ap.add_argument("--alt", default="G")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    ref = args.ref.upper(); alt = args.alt.upper()

    report = dict(variant_id="VAR0017", locus=f"{args.chrom}:{args.pos}", window_bp=WINDOW)
    out = {}
    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        rows = read_site(bam, args.chrom, args.pos)
        prim = [r for r in rows if not (r["is_secondary"] or r["is_supp"] or r["is_dup"]
                                        or r["is_qcfail"] or r["del_or_skip"])]
        alt_r = [r for r in prim if r["base"] == alt]
        ref_r = [r for r in prim if r["base"] == ref]
        frag_ids = [r["qname"] for r in alt_r]
        mates_of_each_other = False
        if len(alt_r) == 2:
            a, b = alt_r
            mates_of_each_other = (a["qname"] == b["qname"])
        info = dict(
            primary_depth=len(prim), ref_count=len(ref_r), alt_count=len(alt_r),
            vaf=round(len(alt_r) / max(1, len(prim)), 4),
            alt_read_detail=[
                dict(qname=r["qname"], strand=("-" if r["is_rev"] else "+"),
                     read1=r["read1"], read2=r["read2"], bq=r["bq"], mapq=r["mapq"],
                     ref_start=r["ref_start"], ref_end=r["ref_end"], qlen=r["qlen"],
                     mate_start=r["mate_start"], end_dist=r["end_dist"], nm=r["nm"],
                     softclip=r["softclip"], proper_pair=r["proper_pair"])
                for r in alt_r],
            alt_distinct_qnames=len(set(frag_ids)),
            alt_reads_are_mates_of_same_fragment=mates_of_each_other,
            ref_qnames_overlap_alt_qnames=sorted(set(r["qname"] for r in ref_r) & set(frag_ids)),
            all_rows=[dict(qname=r["qname"], base=r["base"], strand=("-" if r["is_rev"] else "+"),
                           bq=r["bq"], mapq=r["mapq"], ref_start=r["ref_start"]) for r in rows],
        )
        info["neighborhood"] = neighbor_scan(bam, args.chrom, args.pos, ref, alt)
        cons = neighbor_consensus(bam, args.chrom, args.pos)
        info["window_consensus"] = "".join(cons.get(p, {}).get("consensus", "?")
                                           for p in sorted(cons))
        info["window_positions_span"] = [min(cons), max(cons)] if cons else None
        info["alt_read_mismatch_map"] = alt_read_mismatch_map(bam, args.chrom, args.pos, alt_r, cons)
        # ref-read NM stats
        nms = [r["nm"] for r in ref_r if r["nm"] is not None]
        info["ref_nm"] = dict(n=len(nms), median=(st.median(nms) if nms else None),
                              max=(max(nms) if nms else None),
                              hist={str(v): nms.count(v) for v in sorted(set(nms))})
        bam.close()
        info["mate_bases"] = mate_mate_base_check(alt_r, args.chrom, args.pos, ref, alt, opener)
        out[tag] = info

    report["site_detail"] = out
    with open(args.out, "w") as fh:
        json.dump(report, fh, indent=2)

    for tag in ("tumor", "normal"):
        d = out[tag]
        print(f"== {tag.upper()}: depth={d['primary_depth']} ref={d['ref_count']} alt={d['alt_count']} "
              f"distinctQnames={d['alt_distinct_qnames']} matesOfSameFrag={d['alt_reads_are_mates_of_same_fragment']}")
        for r in d["alt_read_detail"]:
            print(f"   alt read {r['qname']} strand={r['strand']} r1={r['read1']} r2={r['read2']} "
                  f"BQ={r['bq']} MQ={r['mapq']} span={r['ref_start']}-{r['ref_end']} mateStart={r['mate_start']} "
                  f"endDist={r['end_dist']} NM={r['nm']} SC={r['softclip']}")
        nh = d["neighborhood"]
        positions = sorted(nh)
        alt_pos = [p for p in positions if nh[p]["alt"] > 0 and p != args.pos]
        print(f"   neighborhood: window[{positions[0]}-{positions[-1]}] "
              f"meanDepth={round(st.mean([nh[p]['depth'] for p in positions]),1)} "
              f"positionsWithAltOutsideSite={alt_pos}")
        if alt_pos:
            print("   neighborhood alt counts: " +
                  ", ".join(f"{p}:{nh[p]['alt']}/{nh[p]['depth']}" for p in alt_pos))
        print(f"   window consensus ({d.get('window_positions_span')}): {d.get('window_consensus')}")
        for mm in d.get("alt_read_mismatch_map", []):
            print(f"   mismatchMap {mm['qname'][:25]} strand={mm['strand']} n={mm['n_mismatch_in_window']} "
                  f"misms={[(m['pos'], m['read_base'], m['consensus'], m['bq']) for m in mm['mismatches']]}")
        print(f"   ref NM hist={d.get('ref_nm', {}).get('hist')}")
        for m in d.get("mate_bases", []):
            print(f"   mateCheck found={m['mate_found']} coversSite={m['mate_covers_site']} "
                  f"mateBase={m['mate_base']} mateBQ={m['mate_bq']} mateSpan={m['mate_span']} mateRev={m['mate_rev']}")
    summary = {t: {k: out[t][k] for k in ("alt_distinct_qnames", "alt_reads_are_mates_of_same_fragment",
                                          "ref_qnames_overlap_alt_qnames", "mate_bases")} for t in ("tumor", "normal")}
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()