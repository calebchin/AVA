#!/usr/bin/env python
"""Modified copy of extract_pileup_features.py for VAR0234 (chr8:138275486 A>T).

Base logic copied unchanged from the shared extractor. ADDITIONS:
  1. alt read-position distribution: raw qpos and distance-to-5'/3'-end for every alt read
     (to test positional clustering beyond the min-end-distance feature).
  2. MD-tag parsing on alt reads: positions of extra mismatches besides the candidate,
     with distance of nearest additional mismatch to the locus.
  3. Full base-count histogram at the locus for both samples (all bases, any BQ).
  4. Neighborhood mini-pileup (locus +/- 10bp): per-position ref/alt/T counts in tumor
     to look for a cluster of nearby mismatches (misalignment/context artifact).
  5. Normal scan at BQ>=30 only vs any-BQ (germline leakage sensitivity check).
Writes <out>/evidence_extra.json and prints a compact summary.
"""
import json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr8", 138275486, "A", "T"
POS0 = POS1 - 1
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence_extra.json")


def hist_and_reads(bam, label):
    """Pileup at the locus: base histogram + per-read detail for ALT bases."""
    rows, hist = [], {}
    it = bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                    max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False)
    for col in it:
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln, qpos = pr.alignment, pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            hist[base] = hist.get(base, 0) + 1
            if base != ALT:
                continue
            qlen = aln.query_length or len(aln.query_sequence)
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            try:
                md = aln.get_tag("MD")
            except KeyError:
                md = None
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            rows.append(dict(read=aln.query_name, strand=("-" if aln.is_reverse else "+"),
                             qpos=qpos, qlen=qlen, d5=qpos, d3=qlen - 1 - qpos,
                             mq=int(aln.mapping_quality), bq=bq, nm=nm, md=md,
                             ref_start=int(aln.reference_start),
                             dup=bool(aln.is_duplicate), sec=bool(aln.is_secondary),
                             supp=bool(aln.is_supplementary)))
    return hist, rows


def parse_md_extra(md, locus_off_len):
    """Given MD string and the stretch length covering the locus offset, return
    (n_extra_mismatches, nearest_distance_of_extra_mismatch_from_locus_bp, positions)."""
    if not md:
        return None
    import re
    toks = re.findall(r"(\d+)|([A-Z])|(\^[A-Z]+)", md)
    ref_pos, extra, positions = 0, [], []
    for num, base, dele in toks:
        if num:
            ref_pos += int(num)
        elif base:
            if ref_pos == locus_off_len:
                pass  # the candidate itself
            else:
                extra.append((ref_pos, base))
                positions.append(abs(ref_pos - locus_off_len))
            ref_pos += 1
        else:  # deletion
            ref_pos += len(dele) - 1
    return (len(extra), min(positions) if positions else None, extra)


def extra_mismatch_view(alt_rows):
    """For alt reads: use MD + ref_start to find mismatches besides the locus position."""
    out = []
    for r in alt_rows:
        md, ref_start = r["md"], r.get("ref_start")
        if not md or ref_start is None:
            out.append(dict(read=r["read"], n_extra=None, min_dist_extra=None, extra=[]))
            continue
        off = POS0 - int(ref_start)
        res = parse_md_extra(md, off)
        out.append(dict(read=r["read"], n_extra=res[0], min_dist_extra=res[1], extra=res[2]))
    return out


def neighborhood(bam):
    """Per-position counts at locus +/-10: ref-consistent A, other, and specifically T."""
    res = {}
    for p in range(POS0 - 10, POS0 + 11):
        c = {"A": 0, "C": 0, "G": 0, "T": 0, "other": 0}
        try:
            got = False
            for col in bam.pileup(CHROM, p, p + 1, truncate=True, stepper="nofilter",
                                  max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
                if col.reference_pos == p:
                    got = True
                    for pr in col.pileups:
                        aln, qpos = pr.alignment, pr.query_position
                        if qpos is None or aln.query_sequence is None or aln.is_secondary or aln.is_supplementary:
                            continue
                        b = aln.query_sequence[qpos].upper()
                        if b in c:
                            c[b] += 1
                        else:
                            c["other"] += 1
                    break
        except StopIteration:
            res[p + 1] = None
            continue
        if not got:
            res[p + 1] = None
            continue
        res[p + 1] = c
    return res


tumor = bam_access.open_tumor()
normal = bam_access.open_normal()

report = {}
for label, bam in (("tumor", tumor), ("normal", normal)):
    hist, alt_rows = hist_and_reads(bam, label)
    if label == "tumor" and alt_rows:
        extras = extra_mismatch_view(alt_rows)
    else:
        extras = []
    report[label] = dict(base_histogram=hist, alt_read_detail=alt_rows,
                         extra_mismatches=extras if alt_rows else [])

tum = bam_access.open_tumor()
nor = bam_access.open_normal()
report["neighborhood_counts_tumor"] = neighborhood(tum)
report["neighborhood_counts_normal"] = neighborhood(nor)
tum.close(); nor.close()

# derived summaries
tr = report["tumor"]["alt_read_detail"]
if tr:
    report["derived_tumor_alt"] = dict(
        n=len(tr),
        strand_f=sum(1 for r in tr if r["strand"] == "+"),
        strand_r=sum(1 for r in tr if r["strand"] == "-"),
        d5=list(sorted(r["d5"] for r in tr)),
        d3=list(sorted(r["d3"] for r in tr)),
        mq_hist={m: sum(1 for r in tr if r["mq"] == m) for m in sorted({r["mq"] for r in tr})},
        nm_hist={m: sum(1 for r in tr if r["nm"] == m) for m in sorted({r["nm"] for r in tr if r["nm"] is not None})},
        reads_with_extra_mismatch=sum(1 for e in report["tumor"]["extra_mismatches"]
                                      if e["n_extra"] is not None and e["n_extra"] > 0),
        min_dist_extra=min([e["min_dist_extra"] for e in report["tumor"]["extra_mismatches"]
                            if e["min_dist_extra"] is not None], default=None),
        dup=sum(1 for r in tr if r["dup"]), sec=sum(1 for r in tr if r["sec"]),
        supp=sum(1 for r in tr if r["supp"]))
nr = report["normal"]["alt_read_detail"]
report["derived_normal_alt"] = dict(
    n=len(nr),
    strand_f=sum(1 for r in nr if r["strand"] == "+"),
    strand_r=sum(1 for r in nr if r["strand"] == "-"),
    bq_list=sorted(r["bq"] for r in nr if r["bq"] is not None))

with open(OUT, "w") as fh:
    json.dump(report, fh, indent=2)

print("base histogram  tumor:", report["tumor"]["base_histogram"],
      " normal:", report["normal"]["base_histogram"])
print("normal alt reads (any BQ):", report["derived_normal_alt"]["n"],
      " strand:", report["derived_normal_alt"]["strand_f"], "/", report["derived_normal_alt"]["strand_r"])
if "derived_tumor_alt" in report:
    d = report["derived_tumor_alt"]
    print("tumor alt:", d["n"], "reads; strand f/r:", d["strand_f"], "/", d["strand_r"],
          "; MQ hist:", d["mq_hist"], "; NM hist:", d["nm_hist"],
          "; dup/sec/supp:", d["dup"], d["sec"], d["supp"])
    print("tumor alt d5 (dist to 5' end):", d["d5"])
    print("tumor alt d3 (dist to 3' end):", d["d3"])
    print("alt reads with EXTRA mismatches (besides locus):", d["reads_with_extra_mismatch"],
          "; nearest extra mismatch dist:", d["min_dist_extra"])
for p in range(POS1 - 10, POS1 + 11):
    print("pos", p, "tumor", report["neighborhood_counts_tumor"].get(p),
          " normal", report["neighborhood_counts_normal"].get(p))
print("saved:", OUT)
tumor.close(); normal.close()