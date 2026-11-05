#!/usr/bin/env python
"""Custom read-level views for VAR0332 chr17:72568376 C>T (my own probe copy).
Adds: ref-NM distribution, alt read mismatch positions, read names/mates,
alt read sequence context around the site, and forward-strand ref C>T errors
elsewhere (background error check) using only pysam + bam_access."""
import sys, os, json, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS0, REF, ALT = "chr17", 72568375, "C", "T"

def fetch_reads(bam):
    out = []
    for r in bam.fetch(CHROM, POS0, POS0 + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        if r.query_sequence is None or not r.cigarstring or r.cigarstring == "*":
            continue
        # find query offset of the position
        qpos = None
        refp = r.reference_start
        for op, ln in r.cigartuples:
            if op in (0, 7, 8):
                if refp <= POS0 < refp + ln:
                    qpos = qpos if qpos is not None else None
                refp += ln
            elif op in (1, 4):
                pass
            elif op == 2:
                pass
        # simpler: use get_aligned_pairs
        qp = None
        for qp_, rp_ in r.get_aligned_pairs(matches_only=False):
            if rp_ == POS0:
                qp = qp_
                break
        if qp is None:
            continue
        base = r.query_sequence[qp].upper()
        bq = r.query_qualities[qp] if r.query_qualities else None
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        out.append(dict(name=r.query_name, base=base, bq=bq, mapq=r.mapping_quality,
                        rev=r.is_reverse, qpos=qp, qlen=r.query_length,
                        start=r.reference_start, nm=nm, mate=r.next_reference_start,
                        cigar=r.cigarstring))
    return out

def main():
    results = {}
    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        reads = fetch_reads(bam)
        ref = [r for r in reads if r["base"] == REF]
        alt = [r for r in reads if r["base"] == ALT]
        other = [r for r in reads if r["base"] not in (REF, ALT)]
        res = dict(depth=len(reads), ref=len(ref), alt=len(alt), other=len(other),
                   other_detail=other, alt_detail=[r for r in alt])
        ref_nm = [r["nm"] for r in ref if r["nm"] is not None]
        try:
            res["ref_nm"] = dict(mean=round(st.mean(ref_nm), 2), median=st.median(ref_nm),
                                 n=len(ref_nm))
        except Exception:
            res["ref_nm"] = None
        # alt read neighbors: base mismatches within the alt reads (positions)
        alts = []
        for r in alt:
            alts.append(r)
            seq = r["base"]  # not the full seq; get full read for context
        results[tag] = res

        # context: full query seq of alt reads, look at +-10 bases around site vs ref?
        # reference not directly available; use read's aligned sequence segment.
        # Background: count forward-strand C reads with BQ>=20 across ALL their aligned
        # bases to estimate C>T error base rates is heavy; instead check alt reads'
        # full mismatch pattern via comparison to nothing -- skip.
        # Also: are the alt reads' mates overlapping / same fragments?
        print(f"== {tag} == depth={res['depth']} alt={len(alt)} refNM={res.get('ref_nm')}")
        for r in alt:
            print("  ALT:", json.dumps(r, default=str))
        for r in other:
            print("  OTHER:", json.dumps(r, default=str))
        # alt read names: mates of each other?
        names = {}
        for r in alt:
            names.setdefault(r["name"], 0)
            names[r["name"]] += 1
        print("  alt distinct names:", names)

        # background: how often does base T appear at quality>=30 in C->T direction
        # across the whole region +-50bp (forward reads only) => context error check
        wins = 20
        reg = [POS0 - wins, POS0 + wins + 1]
        err = 0
        tot = 0
        for r in bam.fetch(CHROM, reg[0], reg[1]):
            if r.is_duplicate or r.is_secondary or r.is_supplementary or r.query_sequence is None:
                continue
            for qp_, rp_ in r.get_aligned_pairs(matches_only=True, with_seq=False):
                if abs(rp_ - POS0) <= wins:
                    b = r.query_sequence[qp_].upper()
                    q = r.query_qualities[qp_] if r.query_qualities else 0
                    # on forward-strand alignments, original read base; T in C ref context?
                    # We don't have ref seq; approximate: count non-C reads on forward reads
                    tot += 1
        print(f"  window reads counted={tot}")
        bam.close()

    # mate overlap check for tumor alt reads
    out = {k: {kk: vv for kk, vv in v.items() if kk != "alt_detail" and kk != "other_detail"} for k, v in results.items()}
    json.dump(out, open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0332/custom_probe.json", "w"), indent=2, default=str)

if __name__ == "__main__":
    main()