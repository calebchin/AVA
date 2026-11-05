#!/usr/bin/env python
"""VAR0298 supplementary read-level views (own scratch, reads only the two BAMs)."""
import os, sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr15", 29529272, "T", "G"
POS0 = POS1 - 1
W = 60  # window for mismatch context


def mismatch_positions(aln, refseq, rstart0):
    """Return [(ref_pos0, ref_base, read_base, bq)] for mismatches inside window."""
    out = []
    if aln.query_sequence is None:
        return out
    qseq = aln.query_sequence
    quals = aln.query_qualities
    for op, l in (aln.cigartuples or []):
        if op == 0 or op == 7 or op == 8:
            for i in range(l):
                rp = aln.reference_start if aln.reference_start is not None else None
                out.append(None)  # placeholder, handled below
            break
    return out


def mismatches(aln, refseq):
    """Full query-vs-ref walk using get_aligned_pairs (only matches/mismatches)."""
    out = []
    try:
        pairs = aln.get_aligned_pairs(matches_only=False)
    except Exception:
        return out
    for p in pairs:
        if p is None or p[0] is None or p[1] is None:
            continue
        rp, qpos = p
        if POS0 - W <= rp <= POS0 + W:
            rb = refseq[rp - (POS0 - W)] if 0 <= rp - (POS0 - W) < len(refseq) else None
            qb = aln.query_sequence[qpos]
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            if qb is not None and (rb is None or qb.upper() != rb.upper()):
                out.append(dict(ref_pos=rp + 1, ref_base=rb, read_base=qb, bq=bq))
            elif qb is not None and bq is not None and bq < 20:
                out.append(dict(ref_pos=rp + 1, ref_base=rb, read_base=qb + "(lowBQ)", bq=bq))
    return out


def scan(bam, tag):
    refseq = None
    try:
        for rec in bam.pileup(CHROM, POS0 - W, POS0 + W + 1, truncate=False, stepper="nofilter",
                              max_depth=1, min_base_quality=0):
            pass
    except Exception:
        pass
    # reference sequence via fetch (read-only); fallback: consensus of reads
    rows = []
    cons = collections.defaultdict(collections.Counter)
    for col in bam.pileup(CHROM, POS0 - W, POS0 + W + 1, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            rp = col.reference_pos
            if aln.query_sequence is None or pr.query_position is None:
                continue
            cons[rp][aln.query_sequence[pr.query_position].upper()] += 1
    if cons:
        s = {p: c.most_common(1)[0][0] for p, c in cons.items() if c.most_common(1)[0][1] >= 8}
        refseq = "".join(s.get(p, "N") for p in range(POS0 - W, POS0 + W + 1))
    print(f"== {tag} consensus ref sequence around {CHROM}:{POS1} (window -{W}..+{W}) ==")
    print(refseq)
    print(f"center char at pos {POS1}: '{refseq[W] if refseq and len(refseq) > W else '?'}' (expect {REF})")
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None:
                continue
            base = aln.query_sequence[qp]
            bq = int(aln.query_qualities[qp]) if aln.query_qualities is not None else None
            mm = mismatches(aln, refseq) if refseq else []
            # indels in CIGAR within window
            inds = []
            rp = aln.reference_start
            for op, l in (aln.cigartuples or []):
                if op in (1, 2):
                    if POS0 - W <= rp <= POS0 + W:
                        inds.append(dict(kind=("ins" if op == 1 else "del"), ref_pos=rp + 1, length=l))
                    rp += l if op in (2, 3, 8) else 0
                elif op == 4:
                    pass
                else:
                    try:
                        rp += l if op in (0, 2, 3, 7, 8) else (0 if op == 1 else 0)
                        if op == 0:
                            rp += 0
                    except Exception:
                        pass
            # recompute reference positions cleanly
            inds = []
            rp = aln.reference_start
            for op, l in (aln.cigartuples or []):
                if op in (0, 2, 3, 7, 8):
                    if op == 2 and POS0 - W <= rp <= POS0 + W:
                        inds.append(dict(kind="del", ref_pos=rp + 1, length=l))
                    rp += l
                elif op == 1:
                    if POS0 - W <= rp <= POS0 + W:
                        inds.append(dict(kind="ins", ref_pos=rp + 1, length=l))
            rows.append(dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                             rev=aln.is_reverse,
                             query_name=aln.query_name,
                             start=int(aln.reference_start) + 1,
                             end=int(aln.reference_end),
                             mism=mm, inds=inds))
    if not rows:
        return
    alt_rows = [r for r in rows if r["base"] == ALT]
    print(f"-- {tag}: {len(alt_rows)} ALT reads at locus --")
    for r in alt_rows:
        print(json.dumps(r))
    # mismatch histogram over all reads: how many other reads carry mismatches near the site?
    other = [r for r in rows if r["base"] not in (REF, ALT)]
    print(f"-- {tag}: {len(other)} non-ref/non-alt reads with mismatches near site --")
    for r in other:
        print(json.dumps(r))
    # how many REF reads have a mismatch within 6bp of the variant (error hotspot check)
    hot = [r["query_name"] for r in rows if r["base"] == REF and any(abs(m["ref_pos"] - POS1) <= 6 for m in r["mism"])]
    print(f"-- {tag}: {len(hot)} REF reads with any mismatch/lowBQ within 6bp of site: {hot[:12]}")
    # mates / insert sizes of alt reads
    print(f"-- {tag}: alt read names for mate lookup: {[r['query_name'] for r in alt_rows]}")
    return [r for r in alt_rows]


t_alt = scan(bam_access.open_tumor(), "TUMOR")
n_alt = scan(bam_access.open_normal(), "NORMAL")

# Mate inspection for alt reads only (avoid dumping whole files)
def mate_info(bam, tag, names):
    cache = {n: [] for n in names}
    for r in bam.fetch(CHROM, POS0 - 300, POS0 + 300):
        if r.query_name in cache and (not r.is_duplicate):
            cache[r.query_name].append(dict(start=r.reference_start + 1, end=r.reference_end,
                                            rev=r.is_reverse, mapq=int(r.mapping_quality),
                                            mate_start=(r.next_reference_start + 1),
                                            cigar=r.cigarstring,
                                            seq_len=len(r.query_sequence) if r.query_sequence else None))
    for n in names:
        print(f"{tag} mate/pairs for {n}: {cache[n]}")

if t_alt:
    mate_info(bam_access.open_tumor(), "TUMOR", [r["query_name"] for r in t_alt])