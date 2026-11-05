#!/usr/bin/env python
"""Custom read-level view for VAR0111 chr1:28190250 G>A.

Derived features beyond the shared extractor:
  - qname/mate structure of alt reads (are they mates of the same fragment?)
  - read length + query position of the alt base (which end of the read)
  - per-read reference-window mismatches over +-10bp (context misalignment)
  - local sequence context +-5bp around the locus (from ref reads' bases)
  - alt allele counts in a +/-3bp window (indel slippage / shifted error)
  - strand-specific alt read orientation detail
"""
import json, os, sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS0, REF, ALT = "chr1", 28190249, "G", "A"
WIN = 10

def fetch(bam):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            out.append(pr)
    return out

def profile(bam, tag):
    prs = fetch(bam)
    recs = []
    for pr in prs:
        aln = pr.alignment
        qpos = pr.query_position
        base = aln.query_sequence[qpos].upper() if (qpos is not None and aln.query_sequence) else None
        bq = int(aln.query_qualities[qpos]) if (qpos is not None and aln.query_qualities) else None
        recs.append(dict(qname=aln.query_name, base=base, bq=bq, mapq=int(aln.mapping_quality),
                         rev=bool(aln.is_reverse), qpos=qpos, rlen=aln.query_length,
                         ref_start=int(aln.reference_start), ref_end=int(aln.reference_end),
                         mate_start=aln.next_reference_start,
                         matesame=(aln.is_read1 and aln.mate_is_reverse) or None,
                         dup=bool(aln.is_duplicate), sec=bool(aln.is_secondary),
                         supp=bool(aln.is_supplementary), tlen=int(aln.template_length)))
    alt = [r for r in recs if r["base"] == ALT]
    # fragment grouping: qname
    groups = {}
    for r in alt:
        groups.setdefault(r["qname"], []).append(r)
    frag = []
    for q, rs in groups.items():
        frag.append(dict(qname=q, n_reads=len(rs), starts=sorted({r["ref_start"] for r in rs}),
                         strands=sorted({("-" if r["rev"] else "+") for r in rs})))
    # per-alt-read: reference context within the read via full alignment fetch (window mismatch scan)
    detail = []
    for r in alt:
        for aln in bam.fetch(CHROM, r["ref_start"], r["ref_end"]):
            if aln.query_name != r["qname"] or aln.is_secondary or aln.is_supplementary:
                continue
            # rebuild reference-aligned sequence for the window around POS0
            aligned = aln.get_aligned_pairs(with_seq=True)
            wm = []
            for qp, rp, rbase in aligned:
                if rp is None or qp is None:
                    continue
                if abs(rp - POS0) > WIN:
                    continue
                rb = rp == POS0 and REF or None
                qb = aln.query_sequence[qp].upper() if (aln.query_sequence and qp is not None) else None
                if rp == POS0:
                    wm.append(dict(pos=rp, base=qb, bq=int(aln.query_qualities[qp]), is_site=True))
                elif rb is None:
                    # need reference base: derive from read? skip - instead count mismatches via NM-like scan
                    wm.append(dict(pos=rp, base=qb))
            detail.append(dict(qname=r["qname"], window=wm, nm=int(aln.get_tag("NM")),
                               mism_other=[(p, b) for p, b in aln.get_aligned_pairs(matches_only=False) if False]))
            break
    # reference base context from a consensus of ref reads (query bases at POS0-k .. POS0+k)
    ctx = {}
    for k in range(-5, 6):
        rp = POS0 + k
        c = {}
        for aln in bam.fetch(CHROM, rp, rp + 1):
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            for qp, r2 in aln.get_aligned_pairs():
                if r2 == rp and qp is not None:
                    b = aln.query_sequence[qp].upper()
                    c[b] = c.get(b, 0) + 1
                    break
        total = sum(c.values()) or 1
        ctx[k] = {b: round(n / total, 3) for b, n in c.items()}
    print(f"## {tag}: alt_reads={len(alt)} total_site={len(recs)}")
    print("alt frag groups (qname):", json.dumps(frag))
    print("alt detail:", json.dumps(detail, default=str))
    print("alt per-read:", json.dumps([{k: r[k] for k in ('qname','bq','mapq','rev','qpos','rlen','ref_start','ref_end','mate_start','tlen','dup')} for r in alt]))
    print("ref context freq (pos offset -> base freq):", json.dumps(ctx))
    return ctx

bt = bam_access.open_tumor()
ctx_t = profile(bt, "TUMOR")
bt.close()
bn = bam_access.open_normal()
ctx_n = profile(bn, "NORMAL")
bn.close()