"""Custom follow-up checks for VAR0248 chr7:62348498 C>T (copy of shared extractor approach).

Extra features computed here (on top of the shared extractor output):
  A. For each ALT read: number of mismatches vs reference within a +/-W bp window of the
     variant position (alignment-context error burden), and whether the ALT base is the
     SOLE mismatch in that window.
  B. Flanking mismatch density in that window for ALT reads vs REF reads.
  C. Mate info: for each ALT read, fetch its mate; report whether the mate covers the
     site and whether mate also carries ALT (overlap double-counting / fragment-level support),
     and how many DISTINCT fragments (qname) support ALT.
  D. Indel / soft-clip activity within +/-10 bp in the tumor pileup of the region.
  E. ALT-vs-REF read-position distribution along reads (position-in-fragment template view).
  F. Confirm REF allele identity in reads.
"""
import os
import sys
import math
import collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

import pysam  # noqa: E402

CHROM, POS0 = "chr7", 62348498 - 1  # 0-based
REF, ALT = "C", "T"
W = 30          # window for mismatch context
W_INDEL = 10
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0248/extra.json"

import json

out = {}

def get_reference_base(samfile):
    # read the ref via a long reference-consuming read in the pileup: infer from consensus
    # instead: use samfile.get_reference_sequence if available (needs .fai) -- fallback: consensus of ref reads
    return None

def analyze(bam, sample):
    res = {}
    counts = collections.Counter()
    alt_reads, ref_reads = [], []
    indels = collections.Counter()
    for col in bam.pileup(CHROM, POS0 - W_INDEL, POS0 + W_INDEL + 1, stepper="nofilter",
                          min_base_quality=0, truncate=False):
        refpos = col.reference_pos
        if refpos == POS0 - 1 or True:
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
                    continue
                # indel at this position
                if pr.is_del or aln.cigar[0] if False else False:
                    pass
            if refpos != POS0:
                # count indels anchored near site
                for pr in col.pileups:
                    aln = pr.alignment
                    if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
                        continue
                    cig = aln.cigar
                    # find if this refpos is followed by I/D for this read
                    # easier: scan cigar ops with ref offsets
                    rpos = aln.reference_start
                    for op, ln in cig:
                        if op in (2, 4, 5):   # D, S, H consume ref? D consumes ref
                            if op == 2:
                                if abs(rpos - POS0) <= W_INDEL:
                                    indels["D%d" % ln] += 1
                            rpos += ln if op in (0, 2, 3, 9) else 0
                            if op == 4:
                                rpos -= 0
                        elif op == 1:
                            if abs(rpos - POS0) <= W_INDEL:
                                indels["I%d" % ln] += 1
                        elif op in (0, 7, 8):
                            rpos += ln
                        elif op == 3:
                            rpos += ln
    res["indels_near_%dbp" % W_INDEL] = dict(indels)

    # read-level loop
    mismatch_win_alt, mismatch_win_ref = [], []
    sole_alt = 0
    qnames_alt = set()
    mates_cover_alt = mates_cover = 0
    pos_in_read_alt = []
    ref_base_counts = collections.Counter()
    alt_base_counts = collections.Counter()

    for col in bam.pileup(CHROM, POS0, POS0 + 1, stepper="nofilter", min_base_quality=0, truncate=True):
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
                continue
            if pr.is_del or pr.is_refskip:
                continue
            qpos = pr.query_position
            base = aln.query_sequence[qpos].upper()
            bq = aln.query_qualities[qpos] if aln.query_qualities is not None else 0
            if base == REF:
                ref_reads.append(aln)
                ref_base_counts[base] += 1
            elif base == ALT and bq >= 15:
                alt_reads.append((aln, qpos))
                alt_base_counts[base] += 1
            else:
                counts["other_%s" % base] += 1

    # REF base identity check (what letter do ref reads show)
    res["ref_reads_base"] = dict(ref_base_counts)
    res["alt_reads_base"] = dict(alt_base_counts)
    res["other_counts"] = dict(counts)

    # mismatch context per read
    for aln, qpos in alt_reads:
        nmw = 0
        # map ref positions to query positions for aligned blocks
        rpos = aln.reference_start
        qi = 0
        mism_list = []
        for op, ln in aln.cigar:
            if op in (0, 7, 8):  # M/=/X
                # compare query seq to ref? we have no ref fasta; use NM-based approach instead
                qi += ln
                rpos += ln
            elif op == 1:
                mism_list.append(("I", rpos, ln))
                qi += ln
            elif op == 2:
                mism_list.append(("D", rpos, ln))
                rpos += ln
            elif op in (3,):
                rpos += ln
            elif op in (4, 5, 6):
                qi += ln if op == 4 else 0
    # no reference fasta via bam header? try fetch reference from MD tag
    # use MD tag if present
    for aln, qpos in alt_reads:
        md = aln.get_tag("MD") if aln.has_tag("MD") else None
        rpos = aln.reference_start
        mismatches = []  # (refpos, kind)
        if md:
            num = ""
            i = 0
            while i < len(md):
                c = md[i]
                if c.isdigit():
                    num += c
                    i += 1
                    continue
                rpos += int(num or 0)
                num = ""
                if c == "A" or c in "ACGTN":
                    mismatches.append((rpos, c))
                    rpos += 1
                    i += 1
                elif c == "^":
                    j = i + 1
                    seqs = ""
                    while j < len(md) and md[j] in "ACGTN":
                        seqs += md[j]
                        j += 1
                    mismatches.append((rpos, "^" + seqs))
                    rpos += len(seqs)
                    i = j
                else:
                    i += 1
            nearv = [(p, k) for (p, k) in mismatches
                     if abs(p - POS0) <= W and abs(p - POS0) > 0]
            # include substitutions inside window; the variant itself is a mismatch (T vs C)
            var_mm = any(abs(p - POS0) <= 0 and k == ALT for p, k in mismatches)
            nmw = len(nearv) + (1 if var_mm else 0)
            sole = (len(nearv) == 0)
            mismatch_win_alt.append((len(nearv), nmw, sole))
            if sole:
                sole_alt += 1
        else:
            mismatch_win_alt.append((None, None, None))
    with_m = [m for m in mismatch_win_alt if m[0] is not None]
    res["alt_reads_with_MD"] = len(with_m)
    if with_m:
        flanks = [m[0] for m in with_m]
        res["alt_flanking_mismatches_med"] = sorted(flanks)[len(flanks) // 2]
        res["alt_flanking_mismatches_mean"] = round(sum(flanks) / len(flanks), 3)
        res["alt_allele_sole_mismatch_frac"] = round(sum(1 for m in with_m if m[2]) / len(with_m), 3)

    # same for REF reads (subsample)
    refmd = []
    for aln in ref_reads[:200]:
        md = aln.get_tag("MD") if aln.has_tag("MD") else None
        if not md:
            continue
        rpos = aln.reference_start
        num = ""
        i = 0
        nearv = 0
        while i < len(md):
            c = md[i]
            if c.isdigit():
                num += c
                i += 1
                continue
            rpos += int(num or 0)
            num = ""
            if c in "ACGTN":
                if abs(rpos - POS0) <= W:
                    nearv += 1
                rpos += 1
                i += 1
            elif c == "^":
                j = i + 1
                seqs = ""
                while j < len(md) and md[j] in "ACGTN":
                    seqs += md[j]
                    j += 1
                if abs(rpos - POS0) <= W:
                    nearv += 1
                rpos += len(seqs)
                i = j
            else:
                i += 1
        refmd.append(nearv)
    if refmd:
        refmd.sort()
        res["ref_flanking_mismatches_med"] = refmd[len(refmd) // 2]
        res["ref_flanking_mismatches_mean"] = round(sum(refmd) / len(refmd), 3)
        res["ref_reads_with_MD"] = len(refmd)

    # fragments & mates
    frag_alt = set()
    for aln, qpos in alt_reads:
        frag_alt.add(aln.query_name)
        try:
            mate = bam.mate(aln)
        except (ValueError, OSError):
            mate = None
            res["mate_fetch_available"] = False
        if mate is not None and not mate.is_unmapped:
            s, e = mate.reference_start, mate.reference_end or mate.reference_start
            if s <= POS0 < e:
                mates_cover += 1
                # mate base at POS
                mb = None
                mq_ = None
                rpos = mate.reference_start
                qi = 0
                for op, ln in mate.cigar:
                    if op in (0, 7, 8):
                        if rpos <= POS0 < rpos + ln:
                            off = qi + (POS0 - rpos)
                            mb = mate.query_sequence[off].upper()
                            mq_ = mate.query_qualities[off] if mate.query_qualities else None
                            break
                        rpos += ln
                        qi += ln
                    elif op == 1:
                        qi += ln
                    elif op == 2 or op == 3:
                        rpos += ln
                    elif op == 4:
                        qi += ln
                if mb == ALT:
                    mates_cover_alt += 1
                res.setdefault("mate_base_counts", collections.Counter())
                res["mate_base_counts"]["none" if mb is None else mb] += 1
    res["alt_reads"] = len(alt_reads)
    res["alt_distinct_qnames"] = len(frag_alt)
    res["mates_covering_site"] = mates_cover
    res["mates_also_alt"] = mates_cover_alt

    # position of variant within read (fraction along read)
    fr = []
    for aln, qpos in alt_reads:
        L = aln.query_alignment_length
        if L:
            fr.append(round(qpos / L, 3))
    fr.sort()
    if fr:
        res["alt_frac_along_read_med"] = fr[len(fr) // 2]
        res["alt_frac_along_read_min"] = fr[0]
        res["alt_frac_along_read_max"] = fr[-1]

    out[sample] = res
    return res

analyze(open_tumor(), "tumor")
analyze(open_normal(), "normal")

with open(OUT, "w") as f:
    json.dump(out, f, indent=2, default=lambda x: dict(x) if isinstance(x, collections.Counter) else str(x))
print(json.dumps(out, indent=2, default=lambda x: dict(x) if isinstance(x, collections.Counter) else str(x)))