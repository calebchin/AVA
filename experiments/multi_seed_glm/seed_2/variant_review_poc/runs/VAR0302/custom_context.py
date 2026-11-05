"""Custom context view for VAR0302 chr7:140125683 C>G (read-level, blind).

Uses the shared read-only helper bam_access (imported from the shared scripts
dir). Nothing in the shared tree is modified. Output goes to stdout only.
"""
import sys, os
from collections import Counter

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import pysam
import bam_access

CHROM = "chr7"
POS_1 = 140125683          # 1-based
POS0 = POS_1 - 1           # 0-based
REF, ALT = "C", "G"
WIN = 30

def summarize(name, f):
    print(f"===== {name} =====")
    for bam in ():
        pass
    # fetch reads overlapping the window
    reads = list(f.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1))
    # a) per-read mismatches within window, plus which positions differ from ref
    # position-wise alt-allele counts across window for non-reference bases
    pos_nonref = Counter()   # (pos0, base) -> count of reads (primary, non-dup) carrying that non-ref base
    depth_per_pos = Counter()
    read_mismatch = Counter()
    for r in reads:
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped:
            continue
        ref_span = r.get_reference_positions(full_length=True)
        seq = r.query_sequence
        qual = r.query_qualities
        seen = []
        for p, base in zip(ref_span, seq):
            if p is None:
                continue
            if POS0 - WIN <= p <= POS0 + WIN:
                b = base.upper()
                if b in "ACGT":
                    depth_per_pos[p] += 1
                    if b != "C" if p == POS0 else False:
                        pass
                # record non-ref for the target position handled below; here record all non-ref in window
                if b in "ACGT" and b != "N":
                    pos_nonref[(p, b)] += 1
        # ref alleles for the target position only when covered:
        if ref_span and ref_span[0] is not None and ref_span[-1] is not None:
            pass
    # get reference base context via pileup comparison: use the most common base at each position as proxy ref
    print("-- window non-ref/alternate counts by position (proxy-ref = plurality base), --")
    print("-- showing positions with >=2 supporting reads OR the target position --")
    proxy_ref = {}
    for p in range(POS0 - WIN, POS0 + WIN + 1):
        cnt = Counter()
        for r in reads:
            if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped:
                continue
            rp = r.get_reference_positions(full_length=True)
            for pp, base in zip(rp, r.query_sequence):
                if pp == p and base.upper() in "ACGT":
                    cnt[base.upper()] += 1
        if cnt:
            proxy_ref[p] = cnt.most_common(1)[0][0]
        if not cnt:
            continue
        tot = sum(cnt.values())
        lines = []
        for b, c in cnt.most_common():
            if b != proxy_ref[p] or p == POS0:
                lines.append(f"{b}:{c}")
        line = f"pos1={p+1} ref(proxy)={proxy_ref[p]} depth={tot}"
        if lines:
            line += "  nonref-> " + ",".join(lines)
        if lines or p == POS0:
            print(line)
    # b) alt-read focused: the reads supporting G at target, detail their full
    #    mismatch pattern across their aligned span (whole read, not just window)
    print("-- target-alt reads: full-read mismatch summary --")
    alt_reads = []
    for r in reads:
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped:
            continue
        rp = r.get_reference_positions(full_length=True)
        seq = r.query_sequence
        for p, b in zip(rp, seq):
            if p == POS0 and b.upper() == ALT:
                alt_reads.append(r)
                break
    for r in alt_reads:
        rp = r.get_reference_positions(full_length=True)
        mismatch_positions = [p + 1 for p, b in zip(rp, r.query_sequence)
                              if p is not None and b.upper() in "ACGT" and b.upper() != proxy_ref.get(p, "")]
        mate_info = ""
        try:
            if r.mate_is_unmapped:
                mate_info = "mate=unmapped"
            else:
                mate_info = f"mateChrDist=({r.next_reference_id},{r.next_reference_start+1})"
        except Exception:
            mate_info = "mate=?"
        print(f"read start={r.reference_start+1} strand={'-' if r.is_reverse else '+'} "
              f"MQ={r.mapping_quality} len={r.query_length} NM={r.get_tag('NM') if r.has_tag('NM') else '?'} "
              f"{mate_info} nmPos(minDist)= {mismatch_positions[:8]}{'...' if len(mismatch_positions)>8 else ''} (n={len(mismatch_positions)})")
    # c) fragment pairing: how many distinct fragments (QNAMEs) among alt reads, and mate support
    qnames = set()
    mate_alts = 0
    for r in alt_reads:
        qnames.add(r.query_name)
    print(f"target-alt reads={len(alt_reads)} distinct qnames={len(qnames)}")
    print()
    return

t = bam_access.open_tumor()
n = bam_access.open_normal()
summarize("TUMOR", t)
summarize("NORMAL", n)