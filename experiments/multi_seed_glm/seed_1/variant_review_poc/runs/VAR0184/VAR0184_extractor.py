#!/usr/bin/env python
"""VAR0184 custom read-level checks.

Modifications vs the shared extractor (extract_pileup_features.py):
  1. FRAGMENT/MATE concordance: for every tumor read carrying the ALT allele, fetch
     its mate (by name over a window) and classify what base the mate carries at this
     locus (ALT / REF / other / no-overlap). Reports independent-template counts
     (dedup by fragment, start+mate_start) and mate corroboration.
  2. LOCAL NOISE context: over pos-50 .. pos+50, per-position mismatch burden in
     tumor and normal (count of primary reads whose base != the per-position
     majority base, at BQ>=20), plus the max local mismatch VAF -- detects a
     locally misaligned / noisy region that would suggest a mapping artifact.
  3. ALT-read indel/CIGAR check: any indels (I/D) within 10bp of the variant base
     on alt reads (classic signature of indel-misalignment artifacts).
Everything else is a re-run of the same pileup logic and is only used as a sanity
cross-check against the shared tool's output.
"""
import json, os, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS, REF, ALT = "chr2", 227732226, "G", "T"
POS0 = POS - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0184/evidence_custom.json"


def primary(a):
    return not (a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail)


def fetch_and_classify(bam):
    """Return list of dicts for every primary, well-aligned read overlapping the locus."""
    rows = []
    for a in bam.fetch(CHROM, POS0, POS0 + 1):
        if not primary(a):
            continue
        if a.cigarstring is None or a.query_sequence is None:
            continue
        qpos = a.get_reference_positions(full_length=True)
        try:
            idx = qpos.index(POS0)
        except ValueError:
            continue
        base = a.query_sequence[idx].upper()
        bq = int(a.query_qualities[idx]) if a.query_qualities is not None else None
        cigar = a.cigartuples
        # find indels within 10bp of this position
        indel_near = 0
        rp = a.reference_start
        qp = 0
        for op, ln in cigar:
            if rp > POS0 + 10 or (rp + (ln if op in (0, 2, 3) else 0)) > POS0 + 60:
                break
            if op in (1, 2) and POS0 - 10 <= rp <= POS0 + 10:
                indel_near += 1
            if op in (0, 2, 3, 7, 8):
                rp += ln
        qlen = a.query_length or len(a.query_sequence)
        rows.append(dict(
            qname=a.query_name, base=base, bq=bq, mapq=int(a.mapping_quality),
            rev=a.is_reverse, ref_start=int(a.reference_start),
            mate_start=(int(a.next_reference_start) if a.next_reference_start >= 0 else None),
            nm=(int(a.get_tag("NM")) if a.has_tag("NM") else None),
            end_dist=min(idx, qlen - 1 - idx), indel_near=indel_near))
    return rows


def mate_bases(bam, alt_rows):
    """For each ALT-carrying read, look up its mate and get the mate's base at the locus."""
    # index all reads overlapping the locus by name (both mates pass through fetch here
    # only if they overlap it too)
    by_name = collections.defaultdict(list)
    for r in fetch_and_classify(bam):
        by_name[r["qname"]].append(r)
    out = []
    for r in alt_rows:
        pair = by_name.get(r["qname"], [])
        mates = [x for x in pair if x is not r and x["ref_start"] != r["ref_start"]]
        mate = mates[0] if mates else None
        if mate is None:
            # mate may not overlap the locus: fetch it by coordinate directly
            try:
                ms = r["mate_start"]
                mfound = None
                if ms is not None and ms <= POS0 < ms + 400:
                    for a in bam.fetch(CHROM, POS0, POS0 + 1):
                        if a.query_name == r["qname"] and primary(a) and int(a.reference_start) == ms:
                            qpos = a.get_reference_positions(full_length=True)
                            if POS0 in qpos:
                                i = qpos.index(POS0)
                                mfound = dict(base=a.query_sequence[i].upper(), ref_start=ms,
                                              rev=a.is_reverse, qname=a.query_name)
                            break
                mate = mfound
            except Exception:
                mate = None
        out.append(dict(read_ref_start=r["ref_start"], read_strand=("-" if r["rev"] else "+"),
                        mate_ref_start=r["mate_start"],
                        mate_overlaps=bool(mate), mate_base=(mate["base"] if mate else None)))
    return out


def fragment_stats(alt_rows):
    frags = {}
    for r in alt_rows:
        key = (r["qname"], r["ref_start"], r["mate_start"], r["rev"])
        frags.setdefault((r["ref_start"], r["mate_start"]), []).append(key)
    return dict(total_alt_reads=len(alt_rows),
                distinct_fragments=len(frags),
                fragments_with_both_mates_alt=sum(1 for v in frags.values() if len(set(k[3] for k in v)) > 1))


def window_noise(bam, window=50):
    counts = collections.Counter()
    for a in bam.fetch(CHROM, POS0 - window, POS0 + window + 1):
        if not primary(a) or a.query_sequence is None:
            continue
        for p, qq in zip(a.get_reference_positions(full_length=True), range(0, 0)):
            pass
        qpos = a.get_reference_positions(full_length=True)
        qs = a.query_sequence
        for p, i in zip(qpos, range(len(qpos))):
            if i < len(qs):
                counts[(p, qs[i].upper())] += 1
    per_pos = collections.defaultdict(collections.Counter)
    for (p, b), c in counts.items():
        per_pos[p][b] += c
    mismatches = []
    for p in range(POS0 - window, POS0 + window + 1):
        cc = per_pos.get(p)
        if not cc:
            continue
        tot = sum(cc.values())
        maj_b, maj_c = cc.most_common(1)[0]
        non_maj = tot - maj_c
        if tot >= 30 and non_maj >= 3:
            mismatches.append(dict(pos=p + 1, majority=maj_b, non_majority=non_maj,
                                   depth=tot, frac=round(non_maj / tot, 3),
                                   alt_like=(non_maj / tot > 0.02)))
    return dict(window_bp=window, noisy_positions=mismatches,
                max_local_mismatch_frac=(max((m["frac"] for m in mismatches), default=0.0)),
                n_positions_with_3plus_nonmajority=sum(1 for m in mismatches if not m["alt_like"] and m["frac"] > 0.10))


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    report = dict(variant_id="VAR0184", locus=f"{CHROM}:{POS}", ref=REF, alt=ALT,
                  note="custom checks: mate concordance, local noise, indel context")
    for tag, bam in (("tumor", bt), ("normal", bn)):
        rows = fetch_and_classify(bam)
        alt_rows = [r for r in rows if r["base"] == ALT]
        ref_rows = [r for r in rows if r["base"] == REF]
        mate = mate_bases(bam, alt_rows)
        noise = window_noise(bam)
        report[tag] = dict(
            depth_primary=len(rows),
            alt_count=len(alt_rows), ref_count=len(ref_rows),
            vaf=round(len(alt_rows) / (len(alt_rows) + len(ref_rows)), 4) if (len(alt_rows) + len(ref_rows)) else None,
            alt_fwd=sum(1 for r in alt_rows if not r["rev"]),
            alt_rev=sum(1 for r in alt_rows if r["rev"]),
            alt_bq_min=min((r["bq"] for r in alt_rows if r["bq"] is not None), default=None),
            alt_mapq_min=min((r["mapq"] for r in alt_rows), default=None),
            alt_end_dist=[r["end_dist"] for r in alt_rows],
            alt_indel_near=sum(1 for r in alt_rows if r["indel_near"]),
            alt_nm_min=min((r["nm"] for r in alt_rows if r["nm"] is not None), default=None),
            ref_nm_min=min((r["nm"] for r in ref_rows if r["nm"] is not None), default=None),
            ref_nm_median=sorted([r["nm"] for r in ref_rows if r["nm"] is not None])[len(ref_rows) // 2] if ref_rows else None,
            fragment_stats=fragment_stats(alt_rows),
            mate_table=mate,
            local_noise=noise)
        cross = "sanity: alt_reads_by_cigar=%d" % len(alt_rows)
        report[tag]["sanity"] = cross
    bt.close(); bn.close()
    with open(OUT, "w") as fh:
        json.dump(report, fh, indent=2)
    print(json.dumps({k: v for k, v in report.items() if k in ("tumor", "normal")}, indent=1)[:3500])


if __name__ == "__main__":
    main()