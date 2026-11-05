"""VAR0096 extended read-level checks (derived from the shared extractor).

Additional features I judged relevant for this low-alt-count candidate:
  1. Full mismatch profile of each alt read (are the alt reads otherwise clean,
     or do they carry a high burden of other mismatches = misalignment/FFPE style?).
  2. Local error context: mismatch rate at +-10bp around the locus among ALL
     reads (a clustered sequencing-error neighborhood inflates false alt calls).
  3. Overlapping-pair concordance for alt reads (both mates agreeing = real;
     single-mate-only support = possible artifact).
  4. Alt base position along read cycle (low cycle / near-end errors).
  5. Neighbor-base alt count at the exact position in other bases.
"""
import json, os, sys, statistics as st
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr17", 52606256, "G", "A"
POS0 = POS1 - 1
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence_extended.json")
REPORT = {}

def fetch_reads(bam):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            out.append((pr, aln))
    return out

def mismatch_positions(aln, lo, hi):
    """reference positions (0-based) within [lo,hi) where read disagrees with ref"""
    mism = {}
    try:
        seq = aln.get_forward_sequence().upper()
        quals = aln.query_qualities
    except Exception:
        return mism
    if seq is None:
        return mism
    for p in aln.get_aligned_pairs(matches_only=True):
        r0, q0 = p
        if r0 is None or q0 is None:
            continue
        if lo <= r0 < hi:
            refb = REF
            # use the bam reference base via pysam get_reference_sequence if available
            try:
                refb = aln.reference_id and bam.reference_sequence(aln.reference_id)[1][r0:r0+1].upper()
            except Exception:
                pass
            if seq[q0] != refb or (quals is not None and quals[q0] < 20 and False):
                mism[r0] = (seq[q0], int(quals[q0]) if quals is not None else None)
    return mism

def profile(bam, tag):
    rows = fetch_reads(bam)
    alts = []
    total = 0
    for pr, aln in rows:
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        qpos = pr.query_position
        if qpos is None:
            continue
        total += 1
        b = aln.query_sequence[qpos].upper()
        bq = int(aln.query_qualities[qpos]) if aln.query_qualities else None
        if b == ALT:
            alts.append((pr, aln, bq))
    info = dict(primary_depth=total, alt_count=len(alts))
    # per-alt-read diagnostics
    table = []
    for pr, aln, bq in alts:
        qpos = pr.query_position
        qlen = aln.query_length
        # mismatches excluding the variant position itself, full read span
        mism = {r0: v for r0, v in mismatch_positions(aln, aln.reference_start, aln.reference_end or 1 << 30).items() if r0 != POS0}
        # mate overlap check: does the mate cover this position, and with what base?
        mate_ok = mate_base = None
        try:
            mate = bam.mate(aln)
            if mate is not None and mate.is_reverse != aln.is_reverse or True:
                # find mate's covering base at POS0
                mate_base = None
                for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
                    if col.reference_pos != POS0:
                        continue
                    for pr2 in col.pileups:
                        a2 = pr2.alignment
                        if a2.query_name == aln.query_name and a2.is_read1 != aln.is_read1:
                            mate_ok = True
                            if pr2.query_position is not None and a2.query_sequence:
                                mate_base = a2.query_sequence[pr2.query_position].upper()
        except Exception:
            mate_ok = f"err"
        table.append(dict(
            strand="-" if aln.is_reverse else "+", bq=bq, mapq=int(aln.mapping_quality),
            end_dist=min(qpos, qlen - 1 - qpos), qpos=qpos, qlen=qlen,
            nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
            other_mism_count=len(mism),
            other_mism=[dict(rpos0=r1, base=v[0], bq=v[1]) for r1, v in sorted(mism.items())],
            ref_start=int(aln.reference_start),
            inset_frac=round(qpos / qlen, 3),
            mate_covered=bool(mate_ok), mate_base=mate_base))
    info["alt_read_detail"] = table
    # local error context +-10bp: per-position mismatch count among all reads with base qual
    ctx = []
    for col in bam.pileup(CHROM, POS0 - 10, POS0 + 11, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if p == POS0:
            continue
        n = 0; mismatch = 0; other_alts = 0
        # dominant base at this column
        from collections import Counter
        c = Counter()
        for pr2 in col.pileups:
            aln2 = pr2.alignment
            if aln2.is_secondary or aln2.is_supplementary or aln2.is_duplicate:
                continue
            if pr2.query_position is None or aln2.query_sequence is None:
                continue
            b2 = aln2.query_sequence[pr2.query_position].upper()
            c[b2] += 1
            n += 1
        if not c or n == 0:
            continue
        refb = c.most_common(1)[0][0]
        mismatch = sum(v for b2, v in c.items() if b2 != refb)
        ctx.append(dict(rpos1=p + 1, depth=n, refbase=refb,
                        mismatch_n=mismatch, mismatch_frac=round(mismatch / n, 3),
                        counts=dict(c)))
    info["local_error_context_m10_p10"] = ctx
    REPORT[tag] = info

bt = bam_access.open_tumor()
profile(bt, "tumor"); bt.close()
bn = bam_access.open_normal()
profile(bn, "normal"); bn.close()
REPORT["variant"] = dict(locus=f"{CHROM}:{POS1}", ref=REF, alt=ALT)
with open(OUT, "w") as fh:
    json.dump(REPORT, fh, indent=2)
print(json.dumps(REPORT, indent=2))