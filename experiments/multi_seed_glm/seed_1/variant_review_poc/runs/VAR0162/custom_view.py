#!/usr/bin/env python
"""Custom read-level view for VAR0162 CHR8:83388879 C>T (derived from the shared
extractor; runs in my private dir). Extra features:
  - per-alt-read: full BQ profile around the locus, read-mean BQ, mate's base at locus
  - ref-read BQ<20 tally in tumor (context for the alt BQ=11)
  - +-10bp sequence context and neighboring-mismatch burden on alt reads
  - read-orientation-specific counts (FF/FR/RR/RF pair orientation)
"""
import sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS0, REF, ALT = "chr8", 83388879 - 1, "C", "T"
W = 12  # context window half-width

def softclip(aln):
    if aln.cigartuples is None: return 0
    return sum(l for op, l in aln.cigartuples if op == 4)

def collect(bam):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0: continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                out.append(("nonprimary", aln.query_name, None)); continue
            qpos = pr.query_position
            base = bq = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    bq = int(aln.query_qualities[qpos])
            out.append(("prim", aln, (base, bq, qpos)))
    return out

def analyze(tag, bam, locus_pos0=POS0):
    rows = collect(bam)
    prim = [(a, bbg) for st_, a, bbg in rows if st_ == "prim" and bbg is not None]
    ref = [(a, b) for a, (b, q, _) in prim if b == REF]
    alt = [(a, b) for a, (b, q, _) in prim if b == ALT]
    qref = [q for a, (b, q, _) in prim if b == REF]
    print(f"== {tag} == prim={len(prim)} ref={len(ref)} alt={len(alt)} nonprim={sum(1 for r in rows if r[0]=='nonprimary')}")
    if ref:
        print(f"  ref BQ<20: {sum(1 for q in qref if q<20)}/{len(qref)}  "
              f"BQ dist: {sorted(set(qref))[:12]}")
    # context: reference bases from the bam header / first reads
    # per-alt-read detail
    for a, b in alt:
        qpos = None
        for col in bam.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0):
            if col.reference_pos != POS0: continue
            for pr in col.pileups:
                if pr.alignment.query_name == a.query_name and pr.alignment.is_reverse == a.is_reverse:
                    qpos = pr.query_position
        seq = a.query_sequence; qual = a.query_qualities
        lo, hi = max(0, qpos - W), min(len(seq), qpos + W + 1)
        ctx = seq[lo:hi]
        cq = [int(v) for v in qual[lo:hi]]
        # mismatch burden in window (bases differing from ref allele there is crude;
        # instead count NM full-read and window non-reference-consensus later)
        mean_q = round(st.mean(int(v) for v in qual), 1)
        print(f"  ALT read {a.query_name} {'-' if a.is_reverse else '+'} qpos={qpos} "
              f"len={len(seq)} mapq={a.mapping_quality} bq@locus={qual[qpos]} readMeanBQ={mean_q} "
              f"NM={a.get_tag('NM')} sc={softclip(a)} start={a.reference_start} mateRev={a.mate_is_reverse} "
              f"pairOrient={'FR' if (not a.is_reverse and a.mate_is_reverse) else 'RF' if (a.is_reverse and not a.mate_is_reverse) else '??'}")
        print(f"    ctx+-{W}: {ctx}  ctxBQ: {cq}")
        # mate overlap: does the mate cover the locus?
        try:
            m = bam.mate(a)
        except ValueError:
            print("    mate: unavailable (unpaired)"); continue
        mseq = m.query_sequence
        # find locus in mate by reference position walk requires alignment; approximate with pileup again
        mb = mq = None
        for col in bam.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0):
            if col.reference_pos != POS0: continue
            for pr in col.pileups:
                if pr.alignment.query_name == a.query_name and pr.alignment.is_reverse != a.is_reverse:
                    mb = mseq[pr.query_position].upper() if pr.query_position is not None else None
                    mq = int(pr.alignment.query_qualities[pr.query_position]) if (pr.query_position is not None and pr.alignment.query_qualities is not None) else None
        print(f"    mate {m.query_name} covers locus: base={mb} bq={mq} (None = not covering)")

for label, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    b = opener()
    analyze(label, b)
    b.close()