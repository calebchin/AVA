#!/usr/bin/env python
"""VAR0321 custom read-level views (runs only against the two alignment files)."""
import os, sys, json, statistics as st
from collections import Counter, defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr7", 10735797 - 1
REF, ALT = "A", "T"
WIN = 60  # bp context window each side


def local_view(bam, label):
    col_hits = defaultdict(list)  # offset -> [(base, bq, strand, qpos, nm)]
    readlen = Counter()
    for read in bam.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        if read.query_sequence is None:
            continue
        readlen[read.query_length] += 1
        for off in range(POS0 - WIN, POS0 + WIN + 1):
            pairs = read.get_aligned_pairs(matches_only=True)
            idx = off - read.reference_start
            qpos = None
            for rp, qp in pairs:
                if rp == off:
                    qpos = qp
                    break
            if qpos is None:
                continue
            nm = None
            try:
                nm = int(read.get_tag("NM"))
            except KeyError:
                pass
            col_hits[off - POS0].append(dict(
                base=read.query_sequence[qpos].upper(),
                bq=int(read.query_qualities[qpos]),
                strand="-" if read.is_reverse else "+",
                qpos=qpos, nm=nm, start=int(read.reference_start),
                qname=read.query_name, dup=bool(read.is_duplicate),
                mate_start=int(read.next_reference_start) if read.next_reference_start >= 0 else None))

    out = {}
    # variant column
    var = col_hits[0]
    alt_reads = [r for r in var if r["base"] == ALT]
    ref_reads = [r for r in var if r["base"] == REF]
    print(f"== {label} ==  n_reads@site={len(var)} ref={len(ref_reads)} alt={len(alt_reads)}")
    print(f"  read lengths: {dict(readlen)}")
    # single ref read detail
    for r in ref_reads:
        print(f"  REF read detail: bq={r['bq']} strand={r['strand']} qpos={r['qpos']} nm={r['nm']} dup={r['dup']} start={r['start']} name={r['qname']}")
    # nearest-alt-read mate structure: fragment start+mate_start combos
    frags = Counter((r["start"], r["strand"]) for r in alt_reads)
    mate_starts = len({(r["start"], r["mate_start"]) for r in alt_reads})
    print(f"  alt frags(start,strand)={len(frags)} distinct; (start,mate) combos={mate_starts}")
    # duplex-ish: same start, opposite strands (independent molecules)
    strands_by_start = defaultdict(set)
    for r in alt_reads:
        strands_by_start[r["start"]].add(r["strand"])
    both = sum(1 for s in strands_by_start.values() if len(s) == 2)
    print(f"  alt start positions with BOTH strands present: {both}")
    # qpos (read-coordinate) distribution of alt calls
    qlens = sorted(readlen.items())
    # expected near-end fractions for uniform placement given read lengths
    tot_exp5 = tot_exp30 = n_alt = 0
    for r in alt_reads:
        # infer read length: use mode
        L = qlens[0][0] if qlens else 100
        n_alt += 1
        d = min(r["qpos"], L - 1 - r["qpos"])
        tot_exp5 += (5 / L)
        tot_exp30 += (30 / L)
    near5 = sum(1 for r in alt_reads if min(r["qpos"], qlens[0][0] - 1 - r["qpos"]) <= 5)
    near30 = sum(1 for r in alt_reads if min(r["qpos"], qlens[0][0] - 1 - r["qpos"]) <= 30)
    print(f"  alt nearEnd<=5: obs={near5} exp(uniform)={tot_exp5:.1f} ; <=30: obs={near30} exp={tot_exp30:.1f}")
    # mismatch positions nearby for alt reads (local misalignment signature)
    mismatch_hist = Counter()
    alt_nm_detail = []
    return out


def mismatches_around(bam, label, qname_filter=None):
    """For reads spanning the site, list mismatch positions relative to the variant."""
    from collections import defaultdict
    per_read = []
    for read in bam.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1):
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.query_sequence is None:
            continue
        pairs = read.get_aligned_pairs(matches_only=True)
        refseq = read.get_reference_sequence().upper() if read.get_reference_sequence() else None
        mms = []
        for rp, qp in pairs:
            if rp is None or qp is None:
                continue
            if rp < POS0 - WIN or rp > POS0 + WIN:
                continue
            rb = read.get_reference_sequence()
            # cheaper: compare to md? use reference via read.get_reference_sequence is not per-base
            pass
        per_read.append(read)

    # Use pileup columns instead: count non-ref bases per offset, split by read type
    col_counter = defaultdict(Counter)
    sample_col = defaultdict(list)
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, stepper="nofilter",
                          max_depth=100000, min_base_quality=0, ignore_overlaps=True):
        off = col.reference_pos - POS0
        if abs(off) > WIN:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            q = pr.query_position
            if q is None:
                continue
            base = aln.query_sequence[q].upper()
            col_counter[off][base] += 1
            sample_col[off].append((base, int(aln.query_qualities[q]) if aln.query_qualities else None,
                                    "-" if aln.is_reverse else "+"))
    # print columns that are not consensus-pure near the variant
    print(f"== {label}: non-uniform columns within +/-15bp ==")
    for off in range(-15, 16):
        c = col_counter.get(off, Counter())
        if off == 0:
            print(f"  off=0 (variant): {dict(c)}")
            continue
        if len(c) > 1:
            tot = sum(c.values())
            print(f"  off={off:+d}: {dict(c)} (n={tot})")


for name, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    local_view(bam, name)
    mismatches_around(bam, name)
    bam.close()