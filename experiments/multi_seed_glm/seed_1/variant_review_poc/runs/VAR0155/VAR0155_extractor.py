#!/usr/bin/env python
"""VAR0155 custom extension of extract_pileup_features.py.

Additional features beyond the shared extractor:
  1. NM distribution of REF reads (baseline mismatch burden to compare with alt NM).
  2. Local error context: pileup over +/-30 bp window; count non-reference bases
     and specifically A (this alt) at every neighbor position in tumor and normal.
  3. Per-alt-read detail: full position, mate info, whether the two tumor alt reads
     sharing ref_start 30647172 are mates of one fragment or separate fragments.
  4. Alt-count among the 6 tumor alt reads at each neighbor mismach site
     ("shared error" / context-artifact fingerprint).
  5. BQ and end-distance distribution of forward vs reverse alts.
"""
import json, os, sys, statistics as st
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr5", 30647180, "C", "A"
POS0 = POS1 - 1
WIN = 30

def pileup_site(bam):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = bq = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            rows.append(dict(qname=aln.query_name, base=base, bq=bq,
                             mapq=int(aln.mapping_quality), rev=aln.is_reverse, nm=nm,
                             start=int(aln.reference_start),
                             mate_start=(int(aln.next_reference_start) if aln.next_reference_start >= 0 else None),
                             mate_rev=(bool(aln.mate_is_reverse) if aln.is_paired else None),
                             primary=not (aln.is_secondary or aln.is_supplementary or aln.is_duplicate)))
    return [r for r in rows if r["primary"] and r["base"] is not None]

def window_mismatch_profile(bam, alt_set_qnames):
    """For each position in +/-30bp, count non-ref (and A specifically) mismatches."""
    out = {}
    for p in range(POS0 - WIN, POS0 + WIN + 1):
        if p == POS0:
            continue
        counts = {}
        for col in bam.pileup(CHROM, p, p + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != p:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                    continue
                qp = pr.query_position
                if qp is None or aln.query_sequence is None:
                    continue
                b = aln.query_sequence[qp].upper()
                tag = ("A-altread" if (aln.query_name in alt_set_qnames and b == "A")
                       else "A-other" if b == "A"
                       else "nonref-altread" if (aln.query_name in alt_set_qnames and b != "C")
                       else "nonref")
                counts[tag] = counts.get(tag, 0) + 1
        if any(v > 0 for k, v in counts.items() if k != "nonref") or counts.get("nonref", 0) > 3:
            out[p + 1] = counts
    return out

def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    report = {"variant_id": "VAR0155", "locus": f"{CHROM}:{POS1}"}

    for tag, bam in (("tumor", bt), ("normal", bn)):
        rows = pileup_site(bam)
        ref_r = [r for r in rows if r["base"] == REF]
        alt_r = [r for r in rows if r["base"] == ALT]
        ref_nm = [r["nm"] for r in ref_r if r["nm"] is not None]
        alt_nm = [r["nm"] for r in alt_r if r["nm"] is not None]
        qnames = {r["qname"] for r in alt_r}
        # fragment analysis of alt reads
        frags = []
        for r in sorted(alt_r, key=lambda x: (x["start"], x["qname"])):
            frags.append(dict(qname=r["qname"], start=r["start"] + 1, mate_start=r["mate_start"],
                              rev=r["rev"], mate_rev=r["mate_rev"], bq=r["bq"], nm=r["nm"],
                              mapq=r["mapq"]))
        starts = sorted({r["start"] for r in alt_r})
        # unique read names (a fragment seen twice = mates both alt)
        uniq_qnames = len(set(qnames))
        rep = dict(
            n_rows=len(rows), ref=len(ref_r), alt=len(alt_r), vaf=round(len(alt_r) / max(len(ref_r) + len(alt_r), 1), 4),
            ref_nm=dict(n=len(ref_nm), mean=round(st.mean(ref_nm), 2) if ref_nm else None,
                        median=st.median(ref_nm) if ref_nm else None,
                        frac_nm_ge2=round(sum(1 for v in ref_nm if v >= 2) / len(ref_nm), 3) if ref_nm else None),
            alt_nm=dict(n=len(alt_nm), mean=round(st.mean(alt_nm), 2) if alt_nm else None),
            alt_fwd=sum(1 for r in alt_r if not r["rev"]), alt_rev=sum(1 for r in alt_r if r["rev"]),
            ref_fwd=sum(1 for r in ref_r if not r["rev"]), ref_rev=sum(1 for r in ref_r if r["rev"]),
            alt_unique_qnames=uniq_qnames, alt_distinct_starts=len(starts), alt_starts=[s + 1 for s in starts],
            alt_frags=frags,
        )
        rep["window_mismatch"] = window_mismatch_profile(bam, set(qnames))
        report[tag] = rep

    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0155/custom_features.json", "w") as fh:
        json.dump(report, fh, indent=2, default=str)

    for tag in ("tumor", "normal"):
        r = report[tag]
        print(f"{tag.upper()}: ref={r['ref']} alt={r['alt']} vaf={r['vaf']} "
              f"alt_fwd/rev={r['alt_fwd']}/{r['alt_rev']} ref_fwd/rev={r['ref_fwd']}/{r['ref_rev']}")
        print(f"  ref NM mean={r['ref_nm']['mean']} median={r['ref_nm']['median']} frac>=2={r['ref_nm']['frac_nm_ge2']}")
        print(f"  alt NM mean={r['alt_nm']['mean']}  unique qnames={r['alt_unique_qnames']} distinct starts={r['alt_distinct_starts']}")
        for f in r["alt_frags"]:
            print(f"    alt read {f['qname']} start={f['start']} mate_start={f['mate_start']} rev={f['rev']} mate_rev={f['mate_rev']} bq={f['bq']} nm={f['nm']}")
        nz = {p: c for p, c in r["window_mismatch"].items()
              if (c.get("A-altread", 0) + c.get("A-other", 0) + c.get("nonref-altread", 0)) > 0}
        if nz:
            print("  window non-ref sites (pos1: A-in-altreads / A-elsewhere / nonref-in-altreads):")
            for p, c in sorted(nz.items()):
                print(f"    {p}: A_altread={c.get('A-altread',0)} A_other={c.get('A-other',0)} \
nonref_altread={c.get('nonref-altread',0)} other_nonref={c.get('nonref',0)}")

if __name__ == "__main__":
    main()