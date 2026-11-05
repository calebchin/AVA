#!/usr/bin/env python
"""Custom supplementary view for VAR0226 (my own analysis copy).
Adds: NM baseline for ref reads, per-read mismatch positions/bases around the
locus on alt vs ref reads (does the region look noisy / do mismatches cluster?),
neighbor-base composition at the locus, and normal alt scan with lower stringency.
"""
import os, sys, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr4", 134864065, "G", "C"
POS0 = POS1 - 1
WIN = 60  # bp window around locus for mismatch context

def mism_detail(aln, pos0):
    """Positions (ref offset rel to locus) and alt bases of mismatches within WIN."""
    out = []
    try:
        pairs = aln.get_aligned_pairs(matches_only=True)
    except Exception:
        return out
    seq = aln.query_sequence
    quals = aln.query_qualities
    for rp, qp in pairs:
        if rp is None or qp is None or seq is None:
            continue
        if abs(rp - pos0) <= WIN:
            qb = seq[qp].upper()
            rb = bam_ref(rp)
            if qb != rb:
                q = int(quals[qp]) if quals is not None else None
                out.append(dict(rel=rp - pos0, ref=rb, obs=qb, bq=q))
    return out

# reference sequence: build from one long-read region fetch using pileup consensus of ref reads
REFS = {}
def bam_ref(rp):
    if rp in REFS:
        return REFS[rp]
    return "N"

def main():
    tb = bam_access.open_tumor()
    nb = bam_access.open_normal()

    # build local reference from tumor ref-supporting reads by majority at each column
    from collections import Counter
    for col in tb.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, stepper="nofilter",
                         max_depth=1000, min_base_quality=0, ignore_overlaps=False):
        c = Counter()
        for pr in col.pileups:
            a = pr.alignment
            if a.is_duplicate or a.is_secondary or a.is_supplementary or a.mapping_quality < 20:
                continue
            qp = pr.query_position
            if qp is not None and a.query_sequence:
                c[a.query_sequence[qp].upper()] += 1
        if c:
            REFS[col.reference_pos] = c.most_common(1)[0][0]
    print("local_ref_base_at_locus:", REFS.get(POS0, "N"))

    def scan(bam, tag):
        nm_ref, nm_alt = [], []
        mm_ref, mm_alt = [], []
        other = Counter()
        for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != POS0:
                continue
            for pr in col.pileups:
                a = pr.alignment
                if a.is_secondary or a.is_supplementary:
                    continue
                qp = pr.query_position
                if qp is None or a.query_sequence is None:
                    continue
                base = a.query_sequence[qp].upper()
                try:
                    nm = int(a.get_tag("NM"))
                except KeyError:
                    nm = None
                d = mism_detail(a, POS0)
                if base == REF:
                    nm_ref.append(nm); mm_ref.append(d)
                elif base == ALT:
                    nm_alt.append(nm); mm_alt.append(d)
                else:
                    other[base] += 1
        def summarise(mms):
            rels = [m["rel"] for mm in mms for m in mm]
            obs = Counter(m["obs"] for mm in mms for m in mm)
            return dict(n_mismatch=len(rels), rel_positions=sorted(rels),
                        obs_bases=dict(obs))
        print(f"--- {tag} ---")
        print("ref_reads n=%d NM med=%s mean=%.2f" % (len(nm_ref),
              st.median([x for x in nm_ref if x is not None]) if any(x is not None for x in nm_ref) else None,
              st.mean([x for x in nm_ref if x is not None]) if any(x is not None for x in nm_ref) else float('nan')))
        print("ref reads: within-window mismatches:", summarise(mm_ref))
        print("alt_reads n=%d NM list=%s" % (len(nm_alt), nm_alt))
        print("alt reads: within-window mismatches:", summarise(mm_alt))
        print("other bases at locus:", dict(other))

    scan(tb, "TUMOR")
    scan(nb, "NORMAL")

    # normal: count any non-ref base at locus regardless of BQ
    for col in nb.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                         max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        c = Counter()
        for pr in col.pileups:
            a = pr.alignment
            qp = pr.query_position
            if qp is not None and a.query_sequence:
                c[a.query_sequence[qp].upper()] += 1
        print("NORMAL all-base pileup at locus:", dict(c))

if __name__ == "__main__":
    main()