"""Custom probes for VAR0031 chr2:73231720 C>G.

Extends the shared extractor with:
  A. read-position profile: distance-from-read-end distribution for ALL reads at
     the locus (ref AND alt), so we can tell whether 'alt reads cluster near
     ends' is specific to the alt allele or generic to the pileup.
  B. per-alt-read full mismatch profile: every mismatch position in each alt
     read, its local base quality, and whether the same position/base is seen
     in ref reads (shared-position error signature).
  C. neighborhood scan: other MNP/SNV-ish discrepancies (read vs ref) within
     +/- 60bp, per sample, to detect a local misalignment/mis-mapping patch.
  D. ref-read error context: what fraction of REF reads carry >=1 mismatch
     overall (background noise level in the window).
"""
import sys
import os
import json
import collections

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
from bam_access import open_tumor, open_normal  # noqa: E402

import pysam  # noqa: E402

CHROM, POS1, REF, ALT = "chr2", 73231720, "C", "G"
POS0 = POS1 - 1
FLANK = 60

REFSEQ_CACHE = {}


def fetch_region(bam):
    start = POS0 - 200
    end = POS0 + 300
    return list(bam.fetch(CHROM, start, end)), start, end


def mismatches(read):
    """Return list of (refpos0, querybase, refbase_ok) for mismatches within
    the aligned region, from the MD-free approach: compare via cigar."""
    out = []
    rseq = read.get_reference_sequence()
    if not rseq:
        return out
    qpos = 0
    rpos = read.reference_start
    for op, ln in read.cigar:
        if op in (0, 7, 8) or op in (0,):  # M
            seq = read.query_sequence
            qual = read.query_qualities
            for i in range(ln):
                q = seq[qpos + i].upper()
                r = rseq[rpos - read.reference_start + i].upper()
                if q not in (r, "N") and r != "N":
                    bq = qual[qpos + i] if qual else 0
                    out.append((rpos + i, q, r, bq))
            qpos += ln
            rpos += ln
        elif op == 1:  # I
            rpos += 0
            qpos += ln
        elif op == 2 or op == 3:  # D, N
            rpos += ln
        elif op == 4:  # S
            qpos += ln
        elif op == 5 or op == 6:  # H, P
            pass
        else:
            break
    return out


def altread_distance_to_end(read, pos0):
    """min over (pos0 - read.reference_start + 1, read.reference_end - pos0)"""
    left = pos0 - read.reference_start + 1
    right = read.reference_end - pos0
    return min(left, right)


def probe(name, bam):
    reads, _, _ = fetch_region(bam)
    aln = [r for r in reads if not r.is_unmapped]
    primary = [r for r in aln if not r.is_secondary and not r.is_supplementary and not r.is_duplicate]
    res = {"sample": name, "reads_fetched": len(aln)}

    # --- A: read-position profile for all overlapping primary reads
    enddist = []
    n_at_site = 0
    ref_enddist, alt_enddist = [], []
    for r in primary:
        if r.reference_start <= POS0 < (r.reference_end or 0):
            n_at_site += 1
            d = altread_distance_to_end(r, POS0)
            enddist.append(d)
            # base at site
            off = POS0 - r.reference_start
            # adjust for indels: use get_aligned_pairs is slow; approximate via reference offset comparison
            qseq, qqual = r.query_sequence, r.query_qualities
            # robust: walk
            qpos = 0
            rp = r.reference_start
            base = None
            bq = None
            for op, ln in r.cigar:
                if op == 0:
                    if rp <= POS0 < rp + ln:
                        base = qseq[qpos + (POS0 - rp)].upper()
                        bq = qqual[qpos + (POS0 - rp)]
                    qpos += ln
                    rp += ln
                elif op == 1:
                    qpos += ln
                elif op in (2, 3):
                    rp += ln
                elif op == 4:
                    qpos += ln
                elif op in (5, 6):
                    pass
                else:
                    break
            if base is None:
                continue
            if base == REF:
                ref_enddist.append(d)
            elif base == ALT:
                alt_enddist.append(d)
    enddist.sort()
    res["n_primary_overlapping"] = n_at_site
    res["all_enddist"] = enddist
    res["frac_all_within_30"] = round(sum(1 for d in enddist if d <= 30) / max(len(enddist), 1), 3)
    res["ref_enddist_le30"] = sorted(ref_enddist)
    res["ref_frac_within_30"] = round(sum(1 for d in ref_enddist if d <= 30) / max(len(ref_enddist), 1), 3)
    res["alt_enddist"] = sorted(alt_enddist)

    # --- B/D: mismatch profiles
    per_read_mm = []
    pos_mismatch_counter = collections.Counter()  # refpos -> count of reads mismatching there
    pos_err_bases = collections.defaultdict(collections.Counter)
    n_reads_any_mm = 0
    n_alt_reads = 0
    alt_read_details = []
    for r in primary:
        if not (r.reference_start <= POS0 < (r.reference_end or 0)):
            continue
        mms = mismatches(r)
        d = altread_distance_to_end(r, POS0)
        # base at site
        off = POS0 - r.reference_start
        qseq, qqual = r.query_sequence, r.query_qualities
        qpos2, rp2, base, bq = 0, r.reference_start, None, None
        for op, ln in r.cigar:
            if op == 0:
                if rp2 <= POS0 < rp2 + ln:
                    base = qseq[qpos2 + (POS0 - rp2)].upper()
                    bq = qqual[qpos2 + (POS0 - rp2)]
                qpos2 += ln
                rp2 += ln
            elif op == 1:
                qpos2 += ln
            elif op in (2, 3):
                rp2 += ln
            elif op == 4:
                qpos2 += ln
            elif op in (5, 6):
                pass
            else:
                break
        if base is None:
            continue
        is_alt = (base == ALT)
        entry = {
            "name": r.query_name[:14],
            "strand": "-" if r.is_reverse else "+",
            "start": r.reference_start,
            "enddist": d,
            "mapq": r.mapping_quality,
            "len": r.query_length,
            "nm_tag": r.get_tag("NM") if r.has_tag("NM") else None,
            "n_mm_local": len(mms),
            "mismatch_positions": [
                {"pos": p + 1, "read_base": q, "ref_base": rr, "bq": bb, "dist_from_site": p - POS0}
                for (p, q, rr, bb) in mms
            ],
        }
        if mms:
            n_reads_any_mm += 1
            for (p, q, rr, bb) in mms:
                pos_mismatch_counter[p] += 1
                pos_err_bases[p][q] += 1
        if is_alt:
            n_alt_reads += 1
            alt_read_details.append({**entry, "bq_site": bq})
            # full read-level detail including read start/end and mate
            entry["mate_info"] = [
                {"name": rr.query_name[:14], "strand": "-" if rr.is_reverse else "+",
                 "start": rr.reference_start, "site_base":
                 None}
                for rr in []
            ]
        per_read_mm.append(entry)

    res["bg_fract_reads_with_any_mismatch"] = round(n_reads_any_mm / max(len(per_read_mm), 1), 3)
    res["n_alt_reads_found"] = n_alt_reads
    res["alt_read_full_detail"] = alt_read_details
    # positions mismatched in >1 read within +/-60bp
    hotspot = []
    for p, c in sorted(pos_mismatch_counter.items()):
        if abs(p - POS0) <= FLANK and c >= 2:
            hotspot.append({"pos": p + 1, "n_reads": c, "bases": dict(pos_err_bases[p]),
                            "offset_from_site": p - POS0})
    res["mm_hotspots_within_60bp"] = hotspot
    total_mm_calls = sum(pos_mismatch_counter.values())
    res["total_mm_calls_overlapping_reads"] = total_mm_calls
    res["mm_calls_per_read_mean"] = round(total_mm_calls / max(len(per_read_mm), 1), 3)
    return res


def main():
    out = {"variant_id": "VAR0031", "locus": f"{CHROM}:{POS1} {REF}>{ALT}", "probes": []}
    for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
        bam = opener()
        out["probes"].append(probe(name, bam))
        bam.close()
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence_custom.json"), "w") as f:
        json.dump(out, f, indent=2)
    # compact stdout
    for p in out["probes"]:
        print("==", p["sample"], "==")
        print(" primary overlapping:", p["n_primary_overlapping"],
              " frac_all_enddist<=30:", p["frac_all_within_30"],
              " ref_frac_enddist<=30:", p["ref_frac_within_30"])
        print(" ref enddist list:", p["ref_enddist_le30"])
        print(" alt enddist list:", p["alt_enddist"])
        print(" bg frac reads with any mismatch:", p["bg_fract_reads_with_any_mismatch"],
              " mm calls/read:", p["mm_calls_per_read_mean"])
        print(" hotspots:", json.dumps(p["mm_hotspots_within_60bp"]))
        for r in p["alt_read_full_detail"]:
            print("  ALT read:", json.dumps({k: r[k] for k in
                  ("name", "strand", "start", "enddist", "mapq", "bq_site", "nm_tag", "n_mm_local")}))
            for m in r["mismatch_positions"]:
                print("    mm at", m["pos"], "offset", m["dist_from_site"], m["read_base"], ">", m["ref_base"], "bq", m["bq"])


if __name__ == "__main__":
    main()