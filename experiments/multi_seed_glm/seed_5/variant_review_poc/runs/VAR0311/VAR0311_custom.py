"""VAR0311 custom deep-dive.

Goal: decide whether the 4 tumor reads supporting chr7:57956027 A>G look like a
real low-VAF subclonal SNV or like misalignment/sequencing error.
Approach (no external files; read-level only):
  1. Build a per-sample pileup consensus of the local window (+/-60bp) from ALL
     aligned reads, then, for each read overlapping the site, tabulate every
     position in the read where its base differs from that consensus (proxy for
     reference), including distance from read ends -> is the alt mismatch part
     of a broader mismatch cluster in these reads?
  2. Check other-base / low-support alt evidence at neighboring positions in a
     +/-120bp window in tumor and normal (neighbor-variant context).
  3. Per-alt-read detail: mate start, fragment, CIGAR, read-group-ish info.
"""
import sys, os, json, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS0, REF, ALT = "chr7", 57956027 - 1, "A", "G"
WIN = 60          # consensus window
NB_WIN = 120      # neighbor-scan window

def consensus_and_mismatches(bam, sample):
    start, end = POS0 - WIN, POS0 + WIN + 1
    # pass1: pileup consensus over window
    col_counts = {}
    for col in bam.pileup(CHROM, start, end, truncate=True, stepper="nofilter",
                          min_base_quality=0, max_depth=10000):
        refpos = col.reference_pos
        counts = collections.Counter()
        for r in col.pileups:
            if r.is_del or r.is_refskip:
                counts["<del/skip>"] += 1
                continue
            counts[r.alignment.query_sequence[r.query_position].upper()] += 1
        col_counts[refpos] = counts
    consensus = {p: c.most_common(1)[0][0] for p, c in col_counts.items()
                 if c.most_common(1)[0][0] != "<del/skip>"}
    depth = {p: sum(c.values()) for p, c in col_counts.items()}
    # pass2: per-read mismatch list within its overlapped window
    reads = []
    for r in bam.fetch(CHROM, start, end):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        q = r.query_sequence
        if q is None:
            continue
        qlen = r.query_length
        mism = []
        for qpos, refpos in r.get_aligned_pairs(matches_only=True):
            if refpos < start or refpos >= end:
                continue
            qb = q[qpos].upper()
            cb = consensus.get(refpos)
            if cb and qb != cb:
                mism.append((refpos + 1, qb, cb))
        reads.append({
            "name": r.query_name,
            "flag": r.flag,
            "mapq": r.mapping_quality,
            "start": r.reference_start + 1,
            "end": r.reference_end,
            "rlen": r.reference_length,
            "qlen": qlen,
            "cigar": r.cigarstring,
            "mismatches_in_window": mism,
        })
    return consensus, depth, reads

def site_base_and_readinfo(bam, sample):
    out = {"sample": sample, "site_alt_reads": [], "site_ref_reads_n": 0}
    counts = collections.Counter()
    for c in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                        min_base_quality=0, max_depth=10000):
        if c.reference_pos != POS0:
            continue
        for p in c.pileups:
            if p.is_del or p.is_refskip:
                continue
            b = p.alignment.query_sequence[p.query_position].upper()
            counts[b] += 1
            rec = {
                "name": p.alignment.query_name,
                "flag": p.alignment.flag,
                "strand": "-" if p.alignment.is_reverse else "+",
                "mapq": p.alignment.mapping_quality,
                "bq": p.alignment.query_qualities[p.query_position] if p.alignment.query_qualities else None,
                "start": p.alignment.reference_start + 1,
                "end": p.alignment.reference_end,
                "read_len": p.alignment.query_length,
                "dist_to_start": p.query_position,
                "dist_to_end": p.alignment.query_length - p.query_position - 1,
                "cigar": p.alignment.cigarstring,
            }
            if b == ALT:
                out["site_alt_reads"].append(rec)
            elif b == REF:
                out["site_ref_reads_n"] += 1
    out["counts"] = dict(counts)
    return out

def scan_neighbors(bam, sample):
    """Count non-consensus (alt/other) bases at each position within +/-120bp."""
    events = []
    for col in bam.pileup(CHROM, POS0 - NB_WIN, POS0 + NB_WIN + 1, truncate=True,
                          stepper="nofilter", min_base_quality=0, max_depth=10000):
        p = col.reference_pos
        if p == POS0 or col.nsegments == 0:
            continue
        counts = collections.Counter()
        for r in col.pileups:
            if r.is_del or r.is_refskip:
                counts["<delskip>"] += 1
                continue
            counts[r.alignment.query_sequence[r.query_position].upper()] += 1
        tot = sum(counts.values())
        cb, cn = counts.most_common(1)[0]
        for b, n in counts.items():
            if b == cb or b == "<delskip>" or n > max(2, 0.05 * tot):
                continue
            events.append({"pos": p + 1, "base": b, "n": n, "total": tot})
    return events

def main():
    report = {}
    for sample, opener in (("tumor", bam_access.open_tumor),
                           ("normal", bam_access.open_normal)):
        bam = opener()
        site = site_base_and_readinfo(bam, sample)
        cons, depth, reads = consensus_and_mismatches(bam, sample)
        site["consensus_at_site"] = cons.get(POS0)
        site["neighbor_events"] = scan_neighbors(bam, sample)
        namemap = {r["name"] + "|" + str(r["flag"]): r for r in reads}
        for a, (nm, fl) in zip(site["site_alt_reads"],
                               [(a["name"], a["flag"]) for a in site["site_alt_reads"]]):
            r = namemap.get(nm + "|" + str(fl))
            a["mismatches_in_window"] = r["mismatches_in_window"] if r else None
            a["align_len"] = r["rlen"] if r else None
        site["local_depth_profile"] = {p + 1: d for p, d in depth.items()
                                       if abs(p - POS0) <= 5}
        report[sample] = site
        bam.close()
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0311/custom_view.json", "w") as f:
        json.dump(report, f, indent=1)
    # concise stdout summary
    for s, d in report.items():
        print("=== %s ===" % s)
        print("site counts:", d.get("counts"), "consensus:", d.get("consensus_at_site"))
        for a in d["site_alt_reads"]:
            print("  ALT read", a["name"], a["strand"], "mapq", a["mapq"], "bq", a["bq"],
                  "dist_start/end", a["dist_to_start"], a["dist_to_end"],
                  "len", a["align_len"], "cigar", a["cigar"],
                  "start", a["start"])
            print("    mismatches in ±60bp window:", a["mismatches_in_window"])
        print("  neighbor subclonal events (>1 read, <=5%):", d["neighbor_events"][:30])

main()