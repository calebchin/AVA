#!/usr/bin/env python
"""VAR0194 custom read-level diagnostics (built on the shared extractor).

Changes vs shared extract_pileup_features.py (mine, in VAR0194/): adds
  (1) ref-read NM baseline in tumor & normal (to compare against alt-read NM=5);
  (2) full mismatch map of the lone alt read (positions, ref->alt, base qualities)
      so we can tell an isolated G>T miscall from a misaligned read;
  (3) the alt read's mate: does its fragment independently support T at this locus?
  (4) local noise scan: distinct low-VAF non-G mismatches within +/-50bp in tumor
      vs normal at matched depth.
Reads only the two alignment files via bam_access. No labels/annotations.
"""
import json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr6", 152157933, "G", "T"
POS0 = POS1 - 1
FLANK = 50


def mismatch_map(aln, refseq):
    """Mismatched aligned bases with reference identity from a fetched reference window."""
    seq = aln.query_sequence.upper()
    quals = aln.query_qualities or []
    mm = []
    for rp, qp in aln.get_aligned_pairs(matches_only=True):
        if rp is None or qp is None:
            continue
        if rp not in refseq:
            continue
        b = seq[qp]
        if b != refseq[rp]:
            bq = int(quals[qp]) if qp < len(quals) else None
            mm.append(dict(refpos=rp + 1, ref=refseq[rp], read=b, bq=bq))
    return mm


def build_refseq(bam, chrom, pos0, width):
    """Reference bases for [pos0-width, pos0+width] via the pileup columns' ref bases."""
    # No faidx access via bam_access; derive reference identity from consensus of
    # high-BQ forward reads instead (adequate for mismatch context).
    return None


def consensus_reference(bam, chrom, pos0, width=FLANK):
    """Majority base per column from primary, MQ>=30, BQ>=20 reads (tumor)."""
    lo, hi = pos0 - width, pos0 + width + 1
    cols = {}
    for col in bam.pileup(chrom, lo, hi, stepper="nofilter", max_depth=500,
                          min_base_quality=0):
        rp = col.reference_pos
        counts = {}
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            if aln.mapping_quality < 30 or pr.query_position is None:
                continue
            q = aln.query_qualities
            if q is None or int(q[pr.query_position]) < 20:
                continue
            b = aln.query_sequence[pr.query_position].upper()
            counts[b] = counts.get(b, 0) + 1
        if counts:
            cols[rp] = max(counts, key=counts.get)
    return cols


def profile(bam, chrom, pos0, ref, alt):
    refseq = consensus_reference(bam, chrom, pos0)
    reads = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qp = pr.query_position
            base = aln.query_sequence[qp].upper() if (qp is not None and aln.query_sequence) else None
            bq = int(aln.query_qualities[qp]) if (qp is not None and aln.query_qualities) else None
            reads.append(dict(aln=aln, base=base, qpos=qp, bq=bq))
    prim = [r for r in reads if not (r["aln"].is_secondary or r["aln"].is_supplementary
                                     or r["aln"].is_duplicate or r["aln"].is_qcfail)]
    alt_r = [r for r in prim if r["base"] == alt]
    ref_r = [r for r in prim if r["base"] == ref]
    nm_ref = [int(a.get_tag("NM")) for a in (r["aln"] for r in ref_r)
              if a.has_tag("NM")]
    out = dict(depth=len(prim), ref=len(ref_r), alt=len(alt_r),
               ref_nm=dict(n=len(nm_ref), mean=round(st.mean(nm_ref), 2) if nm_ref else None,
                           median=st.median(nm_ref) if nm_ref else None,
                           max=max(nm_ref) if nm_ref else None),
               alt_reads=[])
    names = set()
    for r in alt_r[:10]:
        a = r["aln"]
        mm = mismatch_map(a, refseq)
        nm = int(a.get_tag("NM")) if a.has_tag("NM") else None
        out["alt_reads"].append(dict(
            name=a.query_name, strand=("-" if a.is_reverse else "+"),
            mapq=int(a.mapping_quality), bq=r["bq"], qpos=r["qpos"],
            end_dist=(min(r["qpos"], (a.query_length or len(a.query_sequence)) - 1 - r["qpos"])
                      if r["qpos"] is not None else None),
            nm=nm, n_mm_in_window=len(mm),
            mismatches_within_25bp=[m for m in mm if abs(m["refpos"] - POS1) <= 25],
            mismatches_within_50bp=[m for m in mm if abs(m["refpos"] - POS1) <= 50],
            read_start=a.reference_start + 1,
            mate_ref_start=(a.next_reference_start + 1 if a.next_reference_start is not None else None),
        ))
        names.add(a.query_name)
        out["alt_read_names"] = list(names)
    out["refseq_window_size"] = len(refseq)
    return out, refseq


def noise_scan(bam, chrom, pos0, refseq, label):
    """Non-consensus bases within +/-50bp on primary MQ>=30 reads."""
    lo, hi = pos0 - FLANK, pos0 + FLANK + 1
    events = {}
    depth_per_col = {}
    for col in bam.pileup(chrom, lo, hi, stepper="nofilter", max_depth=2000,
                          min_base_quality=0):
        rp = col.reference_pos
        if rp not in refseq:
            continue
        refb = refseq[rp]
        n_cov = 0; mm = []
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            qp = pr.query_position
            if qp is None:
                continue
            if aln.mapping_quality < 30:
                continue
            n_cov += 1
            b = aln.query_sequence[qp].upper()
            bq = int(aln.query_qualities[qp]) if aln.query_qualities else None
            if b != refb and bq is not None and bq >= 20 and not (rp == pos0 and b == ALT):
                mm.append(b)
        depth_per_col[rp] = n_cov
        if mm and n_cov >= 10:
            events.setdefault(rp + 1, {"ref": refb, "alts": {}})
            for m in mm:
                events[rp + 1]["alts"][m] = events[rp + 1]["alts"].get(m, 0) + 1
    # keep only low-VAF (<=0.15) non-reference events = "noise-like" alt signal
    noise = []
    for p, e in sorted(events.items()):
        tot = sum(e["alts"].values())
        d = depth_per_col.get(p - 1, 0)
        vaf = tot / d if d else None
        if vaf is not None and vaf <= 0.15:
            noise.append(dict(pos=p, ref=e["ref"], alts=e["alts"], vaf=round(vaf, 4)))
    return noise


def mate_support(bam, chrom, pos0, alt, alt_names):
    """Do mates of the alt-supporting reads cover the locus, and what base do they show?"""
    sup = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            if aln.query_name in alt_names:
                sup.append(dict(name=aln.query_name,
                                is_that_read=bool(aln.query_name in alt_names),
                                is_rev=bool(aln.is_reverse), mapq=int(aln.mapping_quality),
                                base=aln.query_sequence[qp].upper()))
    return sup


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    tum, refseq = profile(bt, CHROM, POS0, REF, ALT)
    nor, _ = profile(bn, CHROM, POS0, REF, ALT)
    rep = dict(
        variant_id="VAR0194", locus=f"{CHROM}:{POS1}", change=f"{REF}>{ALT}",
        custom_features="ref-NM baseline; alt-read mismatch map (consensus-ref identity); "
                        "mate support; +/-50bp noise scan",
        tumor=tum, normal=dict(depth=nor["depth"], ref=nor["ref"], alt=nor["alt"],
                               ref_nm=nor["ref_nm"]),
        tumor_noise_scan=noise_scan(bt, CHROM, POS0, refseq, "tumor"),
        normal_noise_scan=noise_scan(bn, CHROM, POS0, refseq, "normal"),
        mate_support=mate_support(bt, CHROM, POS0, ALT, set(tum["alt_read_names"])),
    )
    bt.close(); bn.close()
    out = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0194/custom_features.json"
    with open(out, "w") as fh:
        json.dump(rep, fh, indent=2)
    print(json.dumps({k: rep[k] for k in ("tumor", "normal", "mate_support")}, indent=2, default=str))
    print("tumor_noise:", json.dumps(rep["tumor_noise_scan"]))
    print("normal_noise:", json.dumps(rep["normal_noise_scan"]))
    print("saved:", out)


if __name__ == "__main__":
    main()