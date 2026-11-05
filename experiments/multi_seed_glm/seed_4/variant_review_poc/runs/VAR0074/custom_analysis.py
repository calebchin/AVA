#!/usr/bin/env python
"""Custom deeper-dive for VAR0074 chr1:13378066 C>T (blind, read-level only).

Additions over the shared extractor:
  - ref-read NM baseline vs alt-read NM
  - read lengths + positional position of the variant base within each read,
    stratified by strand, vs the same distribution for ref reads (end/start
    clustering relative to the full coverage footprint)
  - local sequence context (consensus bases pos-2..pos+2 across ref reads;
    CpG test for C>T)
  - +-60bp window mismatch scan: per-position non-ref mismatch counts in tumor
    and normal (noise floor / artifact clustering / other low-VAF alleles)
  - mate/fragment info for alt reads
No labels, no annotations: alignment files only.
"""
import os, sys, json, statistics as st
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM, POS1 = "chr1", 13378066
POS0 = POS1 - 1
WIN = 60  # flanking window to scan


def qpos_and_len(aln, refpos0):
    """query offset aligned to refpos0 and query length, else None."""
    if aln.query_sequence is None:
        return None
    for qp, rp in aln.get_aligned_pairs(matches_only=True):
        if rp == refpos0:
            return qp
    return None


def scan_sample(handle):
    reads_by_site = {}
    fetch = handle.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1)
    for aln in fetch:
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
            continue
        if aln.reference_start > POS0 or (aln.reference_end or 0) <= POS0:
            continue
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            nm = None
        qp = qpos_and_len(aln, POS0)
        rec = dict(
            qpos_site=qp, qlen=aln.query_length,
            is_rev=aln.is_reverse, mapq=aln.mapping_quality, nm=nm,
            ref_start=int(aln.reference_start),
        )
        if qp is not None and aln.query_sequence is not None:
            rec["base_site"] = aln.query_sequence[qp].upper()
            bqs = aln.query_qualities
            rec["bq_site"] = int(bqs[qp]) if bqs is not None else None
        reads_by_site[(aln.query_name, aln.is_reverse)] = rec

    # window mismatch scan: every position in [POS0-WIN, POS0+WIN] with depth>=10
    # count non-consensus calls (consensus = majority base at that site)
    win_counts = {}
    for target in range(POS0 - WIN, POS0 + WIN + 1):
        bases = Counter()
        bqbases = []
        for aln in handle.fetch(CHROM, target, target + 1):
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = qpos_and_len(aln, target)
            if qp is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qp].upper()
            bases[b] += 1
            if aln.query_qualities is not None:
                bqbases.append((b, int(aln.query_qualities[qp])))
        if sum(bases.values()) < 10:
            continue
        cons, ncons = bases.most_common(1)[0]
        nonc = [(b, q) for b, q in bqbases if b != cons]
        win_counts[target + 1] = dict(depth=sum(bases.values()), cons=cons,
                                      counts=dict(bases),
                                      noncons=len(nonc),
                                      noncons_bq_lt30=sum(1 for _, q in nonc if q < 30))
    return reads_by_site, win_counts


def summarize(recs, label):
    alt = [r for r in recs if r.get("base_site") == "T"]
    ref = [r for r in recs if r.get("base_site") == "C"]
    out = {label: {}}
    for name, rs in (("ref", ref), ("alt", alt)):
        d = dict(n=len(rs))
        if rs:
            fwd = [r for r in rs if not r["is_rev"]]
            rev = [r for r in rs if r["is_rev"]]
            d["fwd"] = len(fwd); d["rev"] = len(rev)
            d["qlen"] = dict(Counter(r["qlen"] for r in rs).most_common())
            # distance from the read's LEFT-aligned end (start side) and right end
            d["dist_left"] = dict(Counter(r["qpos_site"] for r in rs))
            d["dist_right"] = dict(Counter(r["qlen"] - 1 - r["qpos_site"] for r in rs))
            d["dist_left_sorted"] = sorted(r["qpos_site"] for r in rs)
            d["dist_right_sorted"] = sorted(r["qlen"] - 1 - r["qpos_site"] for r in rs)
            d["nm"] = dict(Counter(r["nm"] for r in rs if r["nm"] is not None))
            d["mapq"] = dict(Counter(r["mapq"] for r in rs))
            d["starts"] = sorted(set(r["ref_start"] for r in rs))
        out[label][name] = d
    return out


def main():
    res = {}
    bt = bam_access.open_tumor()
    t_recs, t_win = scan_sample(bt)
    bt.close()
    bn = bam_access.open_normal()
    n_recs, n_win = scan_sample(bn)
    bn.close()
    res["tumor"] = summarize(list(t_recs.values()), "site_reads")
    res["normal"] = summarize(list(n_recs.values()), "site_reads")
    res["tumor_window"] = t_win
    res["normal_window"] = n_win

    # context bases from ref reads at the tumor site: bases at POS1-k .. POS1+k
    bt = bam_access.open_tumor()
    ctx = {}
    for off in range(-4, 5):
        t = POS0 + off
        bases = Counter()
        for aln in bt.fetch(CHROM, t, t + 1):
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            qp = qpos_and_len(aln, t)
            if qp is None:
                continue
            bases[aln.query_sequence[qp].upper()] += 1
        ctx[POS1 + off] = bases.most_common()
    bt.close()
    res["context_consensus"] = ctx

    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "custom_evidence.json"), "w") as fh:
        json.dump(res, fh, indent=2)

    # compact print
    for s in ("tumor", "normal"):
        sr = res[s]["site_reads"]
        for k in ("ref", "alt"):
            d = sr[k]
            print(f"[{s}] {k}: n={d.get('n')} fwd={d.get('fwd', '-')} rev={d.get('rev', '-')}")
            print(f"    dist_left={d.get('dist_left_sorted')}")
            print(f"    dist_right={d.get('dist_right_sorted')}")
            print(f"    nm={d.get('nm')} mapq={d.get('mapq')}")
    print("context:", res["context_consensus"])
    print("window: positions with noncons>0 (tumor)")
    for p, d in sorted(t_win.items()):
        if d["noncons"] > 0:
            print(f"  pos{p} {d['cons']}>{set(d['counts']) - {d['cons']}} depth={d['depth']} noncons={d['noncons']} bqLT30={d['noncons_bq_lt30']}")
    print("window: positions with noncons>0 (normal)")
    for p, d in sorted(n_win.items()):
        if d["noncons"] > 0:
            print(f"  pos{p} {d['cons']}>{set(d['counts']) - {d['cons']}} depth={d['depth']} noncons={d['noncons']} bqLT30={d['noncons_bq_lt30']}")


if __name__ == "__main__":
    main()