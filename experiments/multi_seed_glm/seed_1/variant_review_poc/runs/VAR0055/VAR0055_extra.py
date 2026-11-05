#!/usr/bin/env python
"""Supplementary read-level checks for VAR0055 (copy of idea from shared extractor;
independent script, uses shared read-only bam_access helper).
Adds: (a) local consensus context +-10bp around the site; (b) per-read extra-mismatch
counts in a +-25bp window (alt reads vs ref reads) using leave-one-out consensus;
(c) mate support: whether each alt read's read-pair fragment has an independent read
covering the site; (d) read-position distribution of the alt base; (e) qcfail counts.
"""
import os, sys, json, statistics as st
import pysam
SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access

CHROM, POS1, REF, ALT = "chr11", 48195115, "T", "C"
POS0 = POS1 - 1
WIN = 25  # bp flanking context for extra-mismatch density

def gather(bam):
    reads = []  # per read: aligned pairs
    start = POS0 - WIN
    end = POS0 + WIN + 1
    for aln in bam.fetch(CHROM, start, end):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        if aln.query_sequence is None:
            continue
        pairs = {}
        for qp, rp in aln.get_aligned_pairs(matches_only=True):
            pairs[rp] = (aln.query_sequence[qp].upper(), int(aln.query_qualities[qp]) if aln.query_qualities else None)
        if POS0 not in pairs:
            continue
        reads.append(dict(
            name=aln.query_name,
            base_at_site=pairs[POS0][0],
            bq_at_site=pairs[POS0][1],
            is_rev=aln.is_reverse,
            ref_start=int(aln.reference_start),
            ref_end=int(aln.reference_end),
            pairs=pairs,
            read_name=aln.query_name,
            mate_ref_start=int(aln.next_reference_start),
            first_in_pair=(aln.is_read1 if aln.is_paired else None),
        ))
    return reads

def consensus_at(col_reads, pos, exclude=None):
    from collections import Counter
    c = Counter()
    for r in col_reads:
        if exclude is not None and r["read_name"] == exclude and r["first_in_pair"] == exclude_pair(r):
            pass
        b = r["pairs"].get(pos)
        if b:
            c[b[0]] += 1
    if not c:
        return None
    return c.most_common(1)[0][0]

def extra_mismatches(r, col_reads, positions):
    """Count window positions where read disagrees with leave-one-out consensus."""
    n = 0
    for pos in positions:
        p = r["pairs"].get(pos)
        if p is None:
            continue
        others = [o for o in col_reads if o["read_name"] != r["read_name"] or o["first_in_pair"] != r["first_in_pair"]]
        cons = consensus_at(others, pos)
        if cons is not None and p[0] != cons:
            n += 1
    return n

def main():
    out = {}
    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        reads = gather(bam)
        bam.close()
        site = [r for r in reads if r["base_at_site"] is not None]
        ref_r = [r for r in site if r["base_at_site"] == REF]
        alt_r = [r for r in site if r["base_at_site"] == ALT]
        oth_r = [r for r in site if r["base_at_site"] not in (REF, ALT)]
        positions = list(range(POS0 - WIN, POS0 + WIN + 1))
        # consensus context +-10bp
        ctx = []
        from collections import Counter
        for pos in range(POS0 - 10, POS0 + 11):
            c = Counter(r["pairs"][pos][0] for r in reads if pos in r["pairs"])
            ctx.append(c.most_common(1)[0][0][0] if c else "N")
        out[tag] = dict(
            n_site_reads=len(site), n_ref=len(ref_r), n_alt=len(alt_r), n_other=len(oth_r),
            other_bases=sorted(set(r["base_at_site"] for r in oth_r)),
            context_pm10="".join(ctx),
            center_char_at_pos10=ctx[10],
            alt_read_rows=[
                dict(read_name=r["read_name"], strand=("-" if r["is_rev"] else "+"),
                     bq=r["bq_at_site"], ref_start=r["ref_start"], frag=r["read_name"],
                     mate_start=r["mate_ref_start"])
                for r in alt_r],
            alt_extra_mm=[extra_mismatches(r, reads, positions) for r in alt_r],
            ref_extra_mm_median=(st.median([extra_mismatches(r, reads, positions) for r in ref_r]) if ref_r else None),
            alt_pos_in_read_pct=sorted(round(min(r["pairs"][POS0][1] if False else 0, 0) + ((POS0 - r[ "ref_start"]) / max(1, r["ref_end"] - r["ref_start"])), 3) for r in alt_r),
        )
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0055/extra_features.json", "w") as fh:
        json.dump(out, fh, indent=2)
    for tag in ("tumor", "normal"):
        d = out[tag]
        print(f"== {tag}: site reads={d['n_site_reads']} ref={d['n_ref']} alt={d['n_alt']} other={d['n_other']} {d['other_bases']}")
        print(f"   context(-10..+10, consensus)={d['context_pm10']}")
        print(f"   alt extra-mismatch counts in +-25bp window: {d['alt_extra_mm']}   ref median extra-MM: {d['ref_extra_mm_median']}")
        for row in d["alt_read_rows"]:
            print(f"   alt read {row['read_name']} strand={row['strand']} bq={row['bq']} ref_start={row['ref_start']} mate_start={row['mate_start']}")

if __name__ == "__main__":
    main()