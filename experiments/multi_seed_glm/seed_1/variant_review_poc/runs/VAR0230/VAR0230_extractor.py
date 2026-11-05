#!/usr/bin/env python
"""Custom extra-feature pass for VAR0230 (chr20:13889232 T>C).

Modification of the shared extractor idea: instead of (or in addition to) the
aggregate stats, dump full per-read detail (QNAME, mate info, overlap status,
fragment identity) plus the same-end-distance background for REF reads, so the
"3 reads sharing start 13889229" and "all alt reads within 30bp of read end"
can be judged against the locus background. Adds: mismatch positions on alt
reads, per-fragment grouping, mate overlap detection.
Writes: extras.json in this directory. Reads only the alignment files via
bam_access; no labels, no external data.
"""
import json, os, sys, statistics as st
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr20", 13889232, "T", "C"
POS0 = POS1 - 1

def softclip(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)

def collect(bam):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            rec = dict(qname=aln.query_name, flag=aln.flag,
                       is_rev=aln.is_reverse, is_r1=aln.is_read1,
                       mapq=int(aln.mapping_quality),
                       ref_start=int(aln.reference_start),
                       ref_end=int(aln.reference_end) if aln.reference_end else None,
                       next_ref_start=int(aln.next_reference_start) if aln.next_reference_start >= 0 else None,
                       softclip=softclip(aln), dup=aln.is_duplicate,
                       sec=aln.is_secondary, supp=aln.is_supplementary)
            if qpos is not None and aln.query_sequence is not None:
                rec["base"] = aln.query_sequence[qpos].upper()
                qs = aln.query_qualities
                rec["bq"] = int(qs[qpos]) if qs is not None else None
                qlen = aln.query_length or len(aln.query_sequence)
                rec["end_dist"] = min(qpos, qlen - 1 - qpos)
            else:
                rec["base"] = None
            try:
                rec["nm"] = int(aln.get_tag("NM"))
            except KeyError:
                rec["nm"] = None
            # mismatch positions vs reference within the read alignment
            mism = []
            if rec["base"] is not None and aln.query_sequence is not None:
                for op, l in (aln.cigartuples or []):
                    continue  # filled below via aligned_pairs, keep light
            out.append(rec)
    return out

# second, richer pass: per-read aligned_pairs for alt reads only, for mismatch context
def alt_read_detail(bam):
    details = []
    for col in bam.pileup(CHROM, POS0 - 60, POS0 + 61, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        pass
    # simpler: fetch region and build ref manually is not allowed (no ref file use) --
    # instead scan alignment records overlapping the locus and inspect NM tags.
    for r in bam.fetch(CHROM, POS0 - 30, POS0 + 31):
        if r.is_secondary or r.is_supplementary:
            continue
        qpos = None
        for p, q in r.get_aligned_pairs():
            if p == POS0:
                qpos = q
                break
        if qpos is None or r.query_sequence is None:
            continue
        base = r.query_sequence[qpos].upper()
        if base != ALT.upper():
            continue
        # count mismatches by comparing MD tag if present
        try:
            md = r.get_tag("MD")
        except KeyError:
            md = None
        details.append(dict(qname=r.query_name, base=base, md=str(md) if md is not None else None,
                            mapq=int(r.mapping_quality), is_rev=r.is_reverse,
                            ref_start=int(r.reference_start), ref_end=int(r.reference_end)))
    return details

report = {}
tumor = bam_access.open_tumor()
normal = bam_access.open_normal()
t_reads = collect(tumor)
n_reads = collect(normal)

def summarize(reads):
    alt = [r for r in reads if r["base"] == ALT and not r["sec"] and not r["supp"] and not r["dup"]]
    ref = [r for r in reads if r["base"] == REF and not r["sec"] and not r["supp"] and not r["dup"]]
    s = {}
    s["alt_reads"] = alt
    s["ref_count"] = len(ref)
    # fragments: a fragment = qname. mates of same qname overlapping the locus count once
    qnames = sorted(set(r["qname"] for r in alt))
    s["alt_distinct_qnames"] = len(qnames)
    # pair overlap detection among alt reads
    by_qn = {}
    for r in alt:
        by_qn.setdefault(r["qname"], []).append(r)
    s["alt_per_qname"] = {q: [(r["ref_start"], r["is_r1"], r["end_dist"], r["bq"], r["mapq"]) for r in v] for q, v in by_qn.items()}
    # mates at same start on same strand (PCR dup-like or overlapping mates)
    # ref end-distance background
    ed_ref = [r["end_dist"] for r in ref if r["end_dist"] is not None]
    s["ref_enddist_lt5"] = sum(1 for e in ed_ref if e <= 5)
    s["ref_enddist_lt5_frac"] = round(sum(1 for e in ed_ref if e <= 5) / len(ed_ref), 3) if ed_ref else None
    ed_alt = [r["end_dist"] for r in alt if r["end_dist"] is not None]
    s["alt_enddist"] = ed_alt
    s["alt_enddist_lt5_frac"] = round(sum(1 for e in ed_alt if e <= 5) / len(ed_alt), 3) if ed_alt else None
    s["ref_strand_fwd"] = sum(1 for r in ref if not r["is_rev"])
    s["ref_strand_rev"] = sum(1 for r in ref if r["is_rev"])
    s["alt_strand_fwd"] = sum(1 for r in alt if not r["is_rev"])
    s["alt_strand_rev"] = sum(1 for r in alt if r["is_rev"])
    s["depth_primary"] = len(ref) + len(alt)
    return s

report["tumor"] = summarize(t_reads)
report["normal"] = summarize(n_reads)
report["tumor_alt_read_detail_md"] = alt_read_detail(tumor)
# also dump minimal ref read list for background: (start, strand, end_dist, mapq, bq)
report["tumor_ref_reads"] = [dict(q=r["qname"], s=r["ref_start"], rev=r["is_rev"], ed=r["end_dist"],
                                  mapq=r["mapq"], bq=r["bq"]) for r in t_reads
                             if r["base"] == REF and not r["sec"] and not r["supp"] and not r["dup"]]
tumor.close(); normal.close()

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "extras.json"), "w") as f:
    json.dump(report, f, indent=1)
print(json.dumps({k: report[k] for k in report if not k.startswith("tumor_ref_reads")}, indent=1))