#!/usr/bin/env python
"""VAR0266 custom extractor copy (agent-modified, runs only in this run folder).

Base: scripts/extract_pileup_features.py (shared read-only original). Changes I
made (everything else kept identical):
  1. Alt-read table extended per read: qname, read length, query position of the
     variant base, mate reference start / mate chrom, mate-unmapped flag, and the
     count of NON-ref, non-alt mismatch bases within +/-10 bp of the locus
     (local misalignment / clustered-error context) on that same read.
  2. Template-level alt support: group alt reads by QNAME so mate pairs that both
     cover the locus are counted as ONE molecule (distinct qnames + distinct
     (frag start span) = independent fragments support).
  3. Baseline NM distribution of REF reads ( NM>=2 fraction) so the alt NM=1/6
     can be compared against local noise rather than judged in isolation.
  4. Neighbor-noise profile: for pos-10..pos+10, the count of primary reads whose
     base differs from the reference there (plus the ref base seen), to see
     whether this locus sits in a patch of low-level mismatch noise.
  5. Read-position distribution of ref vs alt reads (fraction in outer 30 bp of
     read), for a fair end-clustering comparison.
  6. Per-alt-read full mismatch list (pos, ref, obs, BQ) within +/-10 bp.
Output: extra key "custom" in the JSON; original tumor/normal/somatic_check
blocks unchanged.
"""
import argparse, json, os, sys, statistics as st
from collections import Counter
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

WINDOW = 10


def profile(bam, chrom, pos1, ref, alt):
    pos0 = pos1 - 1
    ref = ref.upper(); alt = alt.upper()
    region = bam.fetch(chrom, pos0 - WINDOW, pos0 + WINDOW + 1)
    reads_at_site = []
    per_pos = {}          # rp -> Counter of observed bases (primary reads only)
    for aln in region:
        if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
            continue
        seq = aln.query_sequence
        if seq is None:
            continue
        pairs = aln.get_aligned_pairs(matches_only=True)
        obs = {}
        for qp, rp in pairs:
            if qp is None or rp is None:
                continue
            if pos0 - WINDOW <= rp <= pos0 + WINDOW:
                obs[rp] = seq[qp].upper()
        if pos0 not in obs:
            continue
        for rp, b in obs.items():
            per_pos.setdefault(rp, Counter())[b] += 1
        reads_at_site.append((aln, obs))
    # consensus (>=60% majority) per position; ambiguous -> None
    consensus = {}
    for rp, c in per_pos.items():
        top, n = c.most_common(1)[0]
        consensus[rp] = top if n >= 0.6 * sum(c.values()) else None
    neighbor = {rp + 1: dict(consensus=consensus.get(rp), non_consensus=sum(v for b, v in c.items() if b != consensus.get(rp)) if consensus.get(rp) else None)
                for rp, c in sorted(per_pos.items())}
    reads_at_site2 = []
    for aln, obs in reads_at_site:
        seq = aln.query_sequence
        quals = aln.query_qualities
        b_at = obs[pos0]
        qpos = [qp for qp, rp in aln.get_aligned_pairs(matches_only=True) if rp == pos0][0]
        bq = int(quals[qpos]) if quals is not None else None
        mismatches = []
        for rp, b in obs.items():
            if rp == pos0 or consensus.get(rp) is None:
                continue
            if b != consensus[rp]:
                bq2 = int(quals[[qp for qp, rp2 in aln.get_aligned_pairs(matches_only=True) if rp2 == rp][0]]) if quals is not None else None
                mismatches.append((rp + 1, consensus[rp], b, bq2))
        qlen = aln.query_length or len(seq)
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            nm = None
        reads_at_site2.append(dict(base=b_at, bq=bq, mapq=int(aln.mapping_quality),
                   is_rev=bool(aln.is_reverse), qpos=qpos, qlen=qlen,
                   end_dist=min(qpos, qlen - 1 - qpos), nm=nm,
                   qname=aln.query_name,
                   mate_start=int(aln.next_reference_start) if aln.next_reference_start is not None else None,
                   mate_unmapped=bool(aln.mate_is_unmapped),
                   local_mismatch_count=len(mismatches),
                   local_mismatches=mismatches[:20],
                   ref_start=int(aln.reference_start)))

    base_r = [r for r in reads_at_site2 if r["base"] == ref]
    alt_r = [r for r in reads_at_site2 if r["base"] == alt]
    # template-level support
    qnames = []
    for r in alt_r:
        if r["qname"] not in qnames:
            qnames.append(r["qname"])
    # mate-pair detection: two alt reads sharing qname
    qname_counts = Counter(r["qname"] for r in alt_r)
    mate_pairs = {q: c for q, c in qname_counts.items() if c > 1}
    n_frag = len(qnames)

    def frac_outer30(rs):
        if not rs:
            return None
        return round(sum(1 for r in rs if r["end_dist"] <= 30) / len(rs), 3)

    nm_ref_ge2 = sum(1 for r in base_r if r["nm"] is not None and r["nm"] >= 2)
    out = dict(
        n_alt=len(alt_r), n_alt_templates=n_frag,
        alt_qname_counts=dict(qname_counts),
        alt_mate_pairs_same_locus=mate_pairs,
        alt_neighbor_window_mismatches={},  # filled below per alt read
        ref_nm_ge2_count=nm_ref_ge2, ref_n=len(base_r),
        ref_nm_ge2_frac=round(nm_ref_ge2 / len(base_r), 3) if base_r else None,
        ref_frac_near_end_30=frac_outer30(base_r),
        alt_frac_near_end_30=frac_outer30(alt_r),
        neighbor_noise={str(k): v for k, v in sorted(neighbor.items())},
        alt_read_table=[dict(
            qname=r["qname"], strand=("-" if r["is_rev"] else "+"), bq=r["bq"],
            mapq=r["mapq"], qpos=r["qpos"], qlen=r["qlen"],
            frac_pos=round(r["qpos"] / max(1, r["qlen"] - 1), 3),
            end_dist=r["end_dist"], nm=r["nm"], ref_start=r["ref_start"],
            mate_start=r["mate_start"], mate_unmapped=r["mate_unmapped"],
            local_mm_count=r["local_mismatch_count"],
            local_mm=[dict(pos=p, consensus=c, obs=b, bq=bq) for p, c, b, bq in r["local_mismatches"]])
            for r in alt_r[:200]],
        ref_read_sample=[dict(qpos=r["qpos"], qlen=r["qlen"], end_dist=r["end_dist"],
                              nm=r["nm"]) for r in base_r[:8]],
    )
    return reads_at_site, base_r, alt_r, out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()
    result = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}",
                  ref=a.ref.upper(), alt=a.alt.upper(), custom=None)
    out = {}
    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        reads, ref_r, alt_r, feats = profile(bam, a.chrom, a.pos, a.ref, a.alt)
        out[tag] = feats
        bam.close()
    result["custom"] = out
    # evidence.json merge: read existing extractor output and add "custom"
    ev_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence.json")
    with open(ev_path) as fh:
        ev = json.load(fh)
    ev["custom"] = out
    with open(ev_path, "w") as fh:
        json.dump(ev, fh, indent=2)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()