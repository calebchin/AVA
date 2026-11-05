#!/usr/bin/env python
"""VAR0304 custom read-level views (my modified extractor additions).

Extra features vs the shared extractor:
  - NM/baseQ distribution of REF reads at the locus (comparison baseline)
  - read1/read2 status and mate coordinates of alt reads (fragment family check)
  - every mismatch each alt read carries across its whole aligned span
    (is the alt base one of several errors on a damaged read?)
  - same reads' reference sequence context: what the ref reads show strand-wise
  - normal-wider window: count alt 'T' support within +/-5bp for reference context
"""
import sys, os, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS, REF, ALT = "chr18", 54239111, "C", "T"
W = 250  # window for neighbor mismatch context (reads span ~150bp)
pos0 = POS - 1

def window_reads(bam):
    out = []
    for r in bam.fetch(CHROM, pos0 - W, pos0 + W):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        out.append(r)
    return out

def mismatches(r):
    """list of (ref_pos0, base, bq) where aligned base != ref genome char at that spot,
    using MD tag if present else derived."""
    out = []
    if r.query_sequence is None or r.cigartuples is None:
        return out
    seq = r.query_sequence.upper()
    refpos = r.reference_start
    qpos = 0
    md = r.get_tag("MD") if r.has_tag("MD") else None
    # derive from MD string
    if md:
        import re
        i = 0
        for tok in re.finditer(r"(\d+)|(([ACGTN]))", str(md)):
            if tok.group(1):
                refpos += int(tok.group(1))
            else:
                b = tok.group(2)
                # find query pos via cigartuples walk is complex; use pair_to_fastq alternative
                # instead: use get_aligned_pairs with matches_only
                pass
    # simpler & robust: aligned pairs
    for qp, rp in r.get_aligned_pairs():
        if rp is None or qp is None:
            continue
        if rp == pos0:
            continue  # the candidate itself, handled separately
        b = seq[qp]
        # ref base unknown without genome; use MD-only mismatches
    # MD-tag based mismatch list:
    if md:
        import re
        refp = r.reference_start
        qseq = r.get_forward_sequence() if r.is_reverse else seq
        cigs = r.cigartuples
        # build ref-pos -> query-pos map for matched (M/=/X) ops
        rp, qp = r.reference_start, 0
        fmap = {}
        for op, l in cigs:
            if op in (0, 7, 8):
                for k in range(l):
                    fmap[rp + k] = qp + k
                rp += l; qp += l
            elif op in (2, 3):
                rp += l
            elif op == 1:
                qp += l
            elif op == 4:
                qp += l
        idx = 0
        m = str(md)
        i = 0
        while i < len(m):
            if m[i].isdigit():
                j = i
                while j < len(m) and m[j].isdigit():
                    j += 1
                refp += int(m[i:j]); i = j
            elif m[i] == "^":
                j = i + 1
                while j < len(m) and m[j].isalpha():
                    j += 1
                refp += j - i - 1; i = j
            else:
                # mismatch at refp
                if refp in fmap and refp != pos0:
                    qpos_m = fmap[refp]
                    bq = r.query_qualities[qpos_m] if r.query_qualities else None
                    out.append((refp + 1, m[i], bq))
                refp += 1; i += 1
    return out

def report(bam, name):
    alts, refs = [], []
    for r in window_reads(bam):
        qdir = r.get_forward_sequence() if r.query_sequence else None
        # position of candidate in this read
        qp = None
        for q, rp in r.get_aligned_pairs():
            if rp == pos0:
                qp = q
                break
        if qp is None:
            continue
        b = r.query_sequence[qp].upper()
        bq = int(r.query_qualities[qp]) if r.query_qualities else None
        rec = dict(start=r.reference_start, strand="-" if r.is_reverse else "+",
                   read1=r.is_read1, read2=r.is_read2,
                   bq=bq, mapq=r.mapping_quality, nm=r.get_tag("NM") if r.has_tag("NM") else None,
                   flag=r.flag, base=b, dup=r.is_duplicate,
                   mate_start=(r.next_reference_start if r.next_reference_id >= 0 else None))
        if b == ALT:
            rec["mismatches"] = mismatches(r)
            rec["end_dist"] = min(qp, len(r.query_sequence) - 1 - qp)
            alts.append(rec)
        elif b == REF:
            rec["mismatches"] = mismatches(r)
            refs.append(rec)
    print(f"===== {name}: {len(alts)} alt / {len(refs)} ref (T-specific) =====")
    for a in alts:
        print(f"ALT {a['base']} bq={a['bq']} mq={a['mapq']} strand={a['strand']} "
          f"read1={a['read1']} read2={a['read2']} dup={a['dup']} start={a['start']} "
          f"mate={a['mate_start']} nm={a['nm']} enddist={a['end_dist']} "
          f"othermm={a['mismatches']}")
    # ref-read NM distribution for comparison
    nms = [x["nm"] for x in refs if x["nm"] is not None]
    from collections import Counter
    print("REF NM dist:", dict(sorted(Counter(nms).items())))
    # how many ref reads carry >=1 MD mismatch in window, and typical bq of those
    withmm = [x for x in refs if x["mismatches"]]
    print(f"REF reads with >=1 MD mismatch in window: {len(withmm)}/{len(refs)}")
    if withmm:
        allbq = [mm[2] for x in withmm for mm in x["mismatches"] if mm[2] is not None]
        print("  mismatch baseq: n=%d mean=%.1f med=%s min=%s max=%s" % (
            len(allbq), st.mean(allbq), st.median(allbq), min(allbq), max(allbq)))
    # alt-start overlap with ref reads (same fragment start = family stack)
    alt_starts = set((a['start'], a['strand']) for a in alts)
    ref_start_set = {}
    for x in refs:
        ref_start_set[(x['start'], x['strand'])] = ref_start_set.get((x['start'], x['strand']), 0) + 1
    for s in alt_starts:
        print(f"  alt start {s}: ref reads sharing exact start/strand = {ref_start_set.get(s,0)}")
    return alts, refs

for path, name in ((bam_access.open_tumor(), "TUMOR"), (bam_access.open_normal(), "NORMAL")):
    with path as bam:
        report(bam, name)