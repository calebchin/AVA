#!/usr/bin/env python
"""VAR0190 extra read-level features (runs alongside the copied extractor).

Changes vs the shared script (documented per task instructions): this is a
SEPARATE addon script in my own workdir; the shared scripts/ tree is untouched.
It adds, for TUMOR and NORMAL at chr8:126623823 G>T:
  - NM distribution of REF-supporting reads (baseline for misalignment comparison)
  - alt-read read lengths and the variant's fractional position within each read
  - unique query names among alt reads (mate-overlap / PCR-family check)
  - presence of indels in CIGAR within +/-10bp of the locus for any primary read
  - per-read mismatch counts vs an inferred local consensus (+/-50bp) for alt vs
    ref reads, plus shared-mismatch positions across alt reads (family signature)
"""
import json, os, sys, statistics as st, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr8", 126623823, "G", "T"
POS0 = POS1 - 1


def agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def profile(bam):
    pos0 = POS0
    # pass 1: reads overlapping the variant site (primary)
    site_reads = []
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            site_reads.append(pr)
    out = {}
    alts, refs = [], []
    for pr in site_reads:
        aln = pr.alignment
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        qp = pr.query_position
        if qp is None or aln.query_sequence is None:
            continue
        base = aln.query_sequence[qp].upper()
        bq = int(aln.query_qualities[qp]) if aln.query_qualities is not None else None
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            nm = None
        rec = dict(qname=aln.query_name, base=base, bq=bq, qp=qp,
                   qlen=aln.query_length or len(aln.query_sequence),
                   is_rev=aln.is_reverse, nm=nm, mapq=int(aln.mapping_quality),
                   ref_start=int(aln.reference_start),
                   has_indel=any(op in (1, 2) for op, _ in (aln.cigartuples or [])))
        if base == ALT:
            alts.append(rec)
        elif base == REF:
            refs.append(rec)
    out["ref_read_nm"] = agg([r["nm"] for r in refs])
    out["ref_read_nm_ge2"] = sum(1 for r in refs if (r["nm"] or 0) >= 2)
    out["ref_has_indel"] = sum(1 for r in refs if r["has_indel"])
    out["alt_read_len"] = agg([r["qlen"] for r in alts])
    out["alt_variant_frac_pos"] = agg([round(r["qp"] / max(r["qlen"] - 1, 1), 3) for r in alts])
    out["alt_unique_qnames"] = len({r["qname"] for r in alts})
    out["alt_qnames"] = sorted({r["qname"] for r in alts})
    out["alt_nm_by_read"] = [dict(qname=r["qname"], is_rev=r["is_rev"], nm=r["nm"],
                                  bq=r["bq"], qp=r["qp"], qlen=r["qlen"],
                                  frac_pos=round(r["qp"] / max(r["qlen"] - 1, 1), 3)) for r in alts]

    # pass 2: window +/-50bp, per-read mismatches vs inferred local consensus
    W = 50
    per_read = collections.defaultdict(dict)  # qname(strand) -> {pos0: base}
    for col in bam.pileup(CHROM, max(pos0 - W, 0), pos0 + W + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if abs(p - pos0) > W:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail or pr.query_position is None:
                continue
            key = (aln.query_name, bool(aln.is_reverse), int(aln.reference_start))
            per_read[key][p] = aln.query_sequence[pr.query_position].upper()
    consensus = {}
    for p in range(max(pos0 - W, 0), pos0 + W + 1):
        b = collections.Counter(d.get(p) for d in per_read.values() if d.get(p))
        if b:
            consensus[p] = b.most_common(1)[0][0]
    cons_ref = consensus.get(pos0)
    out["consensus_at_site"] = cons_ref
    alt_keys = {(r["qname"], r["is_rev"], r["ref_start"]) for r in alts}
    ref_keys = {(r["qname"], r["is_rev"], r["ref_start"]) for r in refs}
    alt_mm, ref_mm, alt_mm_pos = [], [], collections.Counter()
    for k, bmap in per_read.items():
        mism = [p for p, bb in bmap.items() if p in consensus and consensus[p] != bb]
        wm = len(mism)
        if k in alt_keys:
            alt_mm.append(wm)
            for p in mism:
                if p != pos0:
                    alt_mm_pos[p] += 1
        elif k in ref_keys:
            ref_mm.append(wm)
    out["window_mm_alt"] = agg(alt_mm)
    out["window_mm_ref"] = agg(ref_mm)
    out["alt_shared_mismatch_positions"] = []
    for p, c in sorted(alt_mm_pos.items()):
        if c < 3:
            continue
        seen = collections.Counter(bmap[p] for k, bmap in per_read.items() if k in alt_keys and p in bmap)
        out["alt_shared_mismatch_positions"].append(
            dict(pos=p + 1, alt_reads_mismatching=c, consensus_base=consensus.get(p),
                 alt_bases_seen=dict(seen)))
    return out


def main():
    rep = dict(variant_id="VAR0190", locus=f"{CHROM}:{POS1}", ref=REF, alt=ALT,
               addon="extra_features (modified-copy addon, shared script untouched)")
    bt = bam_access.open_tumor()
    rep["tumor_extra"] = profile(bt); bt.close()
    bn = bam_access.open_normal()
    rep["normal_extra"] = profile(bn); bn.close()
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0190/extra_features.json", "w") as fh:
        json.dump(rep, fh, indent=2)
    for tag in ("tumor_extra", "normal_extra"):
        e = rep[tag]
        print(tag, "refNM=", e["ref_read_nm"], "refNM>=2=", e["ref_read_nm_ge2"],
              "refIndel=", e["ref_has_indel"], "altLen=", e["alt_read_len"],
              "altFracPos=", e["alt_variant_frac_pos"], "uniqQ=", e["alt_unique_qnames"],
              "consensus=", e["consensus_at_site"],
              "winMMalt=", e["window_mm_alt"], "winMMref=", e["window_mm_ref"])
        print("   alt_reads:", json.dumps(e["alt_nm_by_read"]))
        print("   shared_mm:", json.dumps(e["alt_shared_mismatch_positions"]))


if __name__ == "__main__":
    main()