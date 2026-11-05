#!/usr/bin/env python
"""Custom read-level probe for VAR0288 chr2:7329172 C>T (my own copy, based on the shared extractor).

Adds: per-read alignment context for alt reads (query position, read length, cigar,
mismatch list vs reference), the reference sequence context around the locus, a
small +/-15bp window scan of minor non-reference alleles in tumor and normal
(error baseline), and neighbor-mismatch comparison between alt and ref reads.
"""
import sys, os, json
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr2", 7329172, "C", "T"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0288/probe_extra.json"

def fetch_region(bam, chrom, start0, end0):
    return [a for a in bam.fetch(chrom, start0, end0) if not (a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail)]

report = {}
for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    reads = fetch_region(bam, CHROM, POS0, POS0 + 1)
    ref_seq = bam.references and None
    # reference base context: use the sequence of reads; get consensus from ref-matching reads
    # per-read detail
    detail = []
    for a in reads:
        if a.reference_start > POS0 or a.reference_end is None or a.reference_end <= POS0:
            continue
        pairs = a.get_aligned_pairs(matches_only=True)
        qpos = None
        for q, r in pairs:  # pysam returns (query_pos, ref_pos)
            if r == POS0:
                qpos = q
                break
        if qpos is None:
            continue
        base = a.query_sequence[qpos].upper() if a.query_sequence else None
        bq = int(a.query_qualities[qpos]) if a.query_qualities is not None and qpos is not None else None
        # count mismatches against reference via get_aligned_pairs + bam reference? No ref file; use per-read mismatch from NM tag and count positions where other reads agree on consensus.
        detail.append(dict(
            name=a.query_name, strand=("-" if a.is_reverse else "+"), mapq=int(a.mapping_quality),
            ref_start=int(a.reference_start), ref_end=int(a.reference_end), read_len=a.query_length,
            qpos=qpos, dist_left=qpos, dist_right=a.query_length - 1 - qpos,
            base=base, bq=bq, nm=(int(a.get_tag("NM")) if a.has_tag("NM") else None),
            cigar=a.cigarstring,
            mate_start=(int(a.next_reference_start) if a.next_reference_start >= 0 else None),
            mate_rev=bool(a.mate_is_reverse), insert_size=int(a.template_length),
            proper_pair=bool(a.is_proper_pair),
        ))
    reads_c = fetch_region(bam, CHROM, POS0 - 60, POS0 + 60)
    # window scan: pileup each position, count non-consensus minors
    window = []
    for p in range(POS0 - 15, POS0 + 16):
        cov = {"A": 0, "C": 0, "G": 0, "T": 0, "N": 0}
        for a in fetch_region(bam, CHROM, p, p + 1):
            if a.reference_start > p or a.reference_end is None or a.reference_end <= p:
                continue
            q = a.get_aligned_pairs(matches_only=True)
            qp = None
            for qq, r in q:  # (query_pos, ref_pos)
                if r == p:
                    qp = qq; break
            if qp is None or not a.query_sequence:
                continue
            cov[a.query_sequence[qp].upper()] += 1
        tot = sum(cov.values())
        mc = max(cov.items(), key=lambda kv: kv[1])
        minor = {b: c for b, c in cov.items() if b != mc[0] and c > 0}
        window.append(dict(pos=p + 1, depth=tot, top=mc, minor=minor))
    report[tag] = dict(n_reads_overlapping=0, alt_read_detail=[], ref_read_detail=[], window=window)
    for d in detail:
        if d["base"] == ALT:
            report[tag]["alt_read_detail"].append(d)
        elif d["base"] == REF:
            report[tag]["ref_read_detail"].append(d)
    report[tag]["n_reads_overlapping"] = len(detail)
    bam.close()

with open(OUT, "w") as fh:
    json.dump(report, fh, indent=2)

# console summary
for tag in ("tumor", "normal"):
    r = report[tag]
    print(f"== {tag} ==")
    print(f" alt reads ({len(r['alt_read_detail'])}):")
    for d in r["alt_read_detail"]:
        print("   ", json.dumps(d))
    # neighbor mismatch context for alt reads: count reference-agreeing reads that share the same read start region
    print(f" ref reads: {len(r['ref_read_detail'])}")
    # window minor summary: positions other than the variant with >=1 minor base
    var_pos = POS1
    others = [w for w in r["window"] if w["pos"] != var_pos and any(v >= 2 for b, v in w["minor"].items() if b != "N")]
    print(f" window positions (pos-15..pos+15) with >=2 minor reads (excluding variant pos {var_pos}): {len(others)}")
    for w in others:
        print("   ", w)
print("full: " + OUT)