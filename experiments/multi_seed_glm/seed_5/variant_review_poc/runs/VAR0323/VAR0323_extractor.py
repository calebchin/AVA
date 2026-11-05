"""Modified extractor copy for VAR0323 (chr11:64774081 A>T).

Base: /Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts/extract_pileup_features.py
Changes vs the shared script (read-level deep dive only):
  - per-read table with read name, MD/NM tags, CIGAR, flag, mate ref/start
  - MD-tag mismatch profiles of ALT reads vs REF reads at this site
  - extended pileup context (pos-30..pos+30) in TUMOR and NORMAL: per-position
    A/C/G/T counts, to see any nearby mismatch co-occurring on alt reads
  - the "other base" read at the site identified
  - fragment (qname / mate) relationship of alt reads
No verdict logic; features only.
"""
import os, sys, json, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa

CHROM, POS, REF, ALT = "chr11", 64774081, "A", "T"
POS0 = POS - 1  # 0-based
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0323/VAR0323_deep.json"


def pileup_window(bam, chrom, pos0, window=30):
    """Per-position base counts with per-read detail, from reads overlapping the site."""
    res = {}
    for p in range(pos0, pos0 + 1):
        pass
    # use fetch on a region and manually map bases (avoids pileup filters)
    start = pos0 - window
    end = pos0 + window + 1
    counts = collections.defaultdict(collections.Counter)
    qinfo = collections.defaultdict(lambda: collections.defaultdict(list))  # pos -> base -> [(qname,bq,flag)]
    for read in bam.fetch(chrom, max(0, start), end):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        ap = read.get_aligned_pairs(matches_only=True, with_seq=False)  # (query_pos, ref_pos)
        for q_p, r_p in ap:
            if start <= r_p <= pos0 + window:
                base = read.query_sequence[q_p]
                bq = read.query_qualities[q_p]
                counts[r_p][base] += 1
                qinfo[r_p][base].append((read.query_name, bq, read.flag))
    return counts, qinfo


def read_details(bam, chrom, pos0):
    rows = []
    for read in bam.fetch(chrom, pos0, pos0 + 1):
        if read.is_unmapped:
            continue
        ap = read.get_aligned_pairs(matches_only=True, with_seq=False)  # tuples are (query_pos, ref_pos) in pysam 0.24
        qp = None
        for q_p, r_p in ap:
            if r_p == pos0:
                qp = q_p
                break
        base = bq = None
        if qp is not None:
            base = read.query_sequence[qp]
            bq = read.query_qualities[qp]
        rows.append({
            "qname": read.query_name,
            "flag": read.flag,
            "is_alt_supporting": base == ALT,
            "base": base,
            "bq": bq,
            "mapq": read.mapping_quality,
            "cigar": read.cigarstring,
            "NM": read.get_tag("NM") if read.has_tag("NM") else None,
            "MD": read.get_tag("MD") if read.has_tag("MD") else None,
            "ref_start": read.reference_start + 1,
            "ref_end": read.reference_end,
            "mate_ref": read.next_reference_name if read.next_reference_id >= 0 else None,
            "mate_start": read.next_reference_start + 1 if read.next_reference_start >= 0 else None,
            "dup": read.is_duplicate,
            "sec": read.is_secondary,
            "supp": read.is_supplementary,
            "len": read.query_length,
            "end_dist": min(pos0 - read.reference_start, (read.reference_end - 1) - pos0),
        })
    return rows


report = {}
for label, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    counts, qinfo = pileup_window(bam, CHROM, POS0)
    detail = read_details(bam, CHROM, POS0)
    win = {}
    for p in range(POS0 - 30, POS0 + 31):
        c = counts.get(p)
        if c and sum(c.values()) >= 40:
            tot = sum(c.values())
            win[p + 1] = {b: c[b] for b in "ACGT"} | {"total": tot}
    # MD profiles
    alt_md = [r["MD"] for r in detail if r["is_alt_supporting"]]
    alt_nm = [r["NM"] for r in detail if r["is_alt_supporting"]]
    alt_q = [(r["qname"], r["MD"], r["NM"], r["strand"] if "strand" in r else ("+" if (r["flag"] & 16) == 0 else "-"), r["end_dist"], r["bq"], r["mapq"], r["cigar"], r["mate_start"]) for r in detail if r["is_alt_supporting"]]
    ref_md_counter = collections.Counter(r["MD"] for r in detail if r["base"] == REF and r["MD"] is not None)
    other = [r for r in detail if r["base"] is not None and r["base"] not in (REF, ALT)]
    report[label] = {
        "site_reads": len(detail),
        "alt_reads": alt_q,
        "alt_MD": alt_md,
        "alt_NM": alt_nm,
        "ref_MD_top": ref_md_counter.most_common(5),
        "other_base_reads": other,
        "nonprimary": [r for r in detail if r["sec"] or r["supp"]],
        "dups": [r["qname"] for r in detail if r["dup"]],
        "window_counts": win,
    }
    bam.close()

with open(OUT, "w") as f:
    json.dump(report, f, indent=1)

# console summary
for label, rep in report.items():
    print("=" * 20, label.upper())
    print("reads at site:", rep["site_reads"])
    for r in rep["alt_reads"]:
        print(f"  ALT {r[0]} strand={r[3]} MD={r[1]} NM={r[2]} enddist={r[4]} bq={r[5]} mq={r[6]} cigar={r[7]} mate_start={r[8]}")
    print("alt MD tags:", rep["alt_MD"])
    print("ref MD top:", rep["ref_MD_top"])
    print("other-base reads:", rep["other_base_reads"])
    print("site counts:", rep["window_counts"].get(POS, "?"))
    # show positions (other than POS) with any non-major base >= 2
    print("noise positions (minor count>=2):")
    for p, c in sorted(rep["window_counts"].items()):
        if p == POS:
            continue
        tot = c.pop("total", None)
        minor = {b: n for b, n in c.items() if 0 < n and n < tot * 0.9}
        if minor and max(minor.values()) >= 2:
            print(f"   pos {p} ({p-POS:+d}): {minor} / {tot}")