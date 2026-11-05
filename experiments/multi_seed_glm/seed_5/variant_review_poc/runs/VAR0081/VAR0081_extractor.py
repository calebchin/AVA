#!/usr/bin/env python
"""VAR0081 custom extractor -- copy of the shared script with added views:
  - qname/fragment identity of alt reads (are 9 'distinct starts' 9 true fragments?)
  - offset of alt base from BOTH read ends, read length
  - per-read mismatch map over +/-100bp for alt reads (clean vs misaligned pattern)
  - window pileup of alt/other counts +/-50bp for any neighboring variant / strand dip
  - sequence context +/-10bp around the locus (homopolymer/repeat check)
Modifies the shared extract_pileup_features.py per the task instructions.
"""
import json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr7", 105598606, "G", "T"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0081/custom_evidence.json"


def fetch_region_reads(bam, chrom, start0, end0):
    out = []
    for aln in bam.fetch(chrom, start0, end0):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        out.append(aln)
    return out


def base_at(aln, pos0):
    """base + bq of the read at reference pos0, or None."""
    seq = aln.query_sequence
    if seq is None or aln.cigarstring is None:
        return None, None
    ref_pos = aln.reference_start
    qi = 0
    for op, l in (aln.cigartuples or []):
        if op in (5,):
            continue  # hard clip
        if op == 4:
            qi += l
            continue
        if op in (2, 3):  # D / N consume ref only
            ref_pos += l
            continue
        if op in (0, 7, 8):  # M / = / X consume both
            if ref_pos <= pos0 < ref_pos + l:
                off = qi + (pos0 - ref_pos)
                bq = int(aln.query_qualities[off]) if aln.query_qualities is not None else None
                return seq[off].upper(), bq
            ref_pos += l
            qi += l
        elif op == 1:  # I
            qi += l
        else:
            ref_pos += l
    return None, None


def offsets_of(aln, pos0):
    """Return (left_off, right_off, qlen) of the reference pos0 inside the read, else None."""
    seq = aln.query_sequence
    if seq is None:
        return None
    ref_pos = aln.reference_start
    qi = 0
    for op, l in (aln.cigartuples or []):
        if op == 5:
            continue
        if op == 4:
            qi += l
            continue
        if op in (2, 3):
            ref_pos += l
            continue
        if op in (0, 7, 8):
            if ref_pos <= pos0 < ref_pos + l:
                off = qi + (pos0 - ref_pos)
                qlen = aln.query_length or len(seq)
                return off, qlen - 1 - off, qlen
            ref_pos += l
            qi += l
        elif op == 1:
            qi += l
        else:
            ref_pos += l
    return None


def mismatches_vs_ref(aln, refseq_region, region_start0):
    """positions (ref coords) where read seq != refseq (M/=/X ops only)."""
    seq = aln.query_sequence
    out = []
    ref_pos = aln.reference_start
    qi = 0
    for op, l in (aln.cigartuples or []):
        if op == 5:
            continue
        if op == 4:
            qi += l
            continue
        if op in (2, 3):
            ref_pos += l
            continue
        if op in (0, 7, 8):
            for k in range(l):
                rp = ref_pos + k
                idx = region_start0 is not None
                if region_start0 <= rp < region_start0 + len(refseq_region):
                    rbase = refseq_region[rp - region_start0].upper()
                    if idx and rbase in "ACGT" and seq[qi + k].upper() != rbase:
                        out.append(rp)
            ref_pos += l
            qi += l
        elif op == 1:
            qi += l
        else:
            ref_pos += l
    return out


def get_context(bam, chrom, start0, end0):
    """derive reference sequence for the region from consensus of high-MQ reads (no .fasta)."""
    counts = {p: {} for p in range(start0, end0)}
    for aln in fetch_region_reads(bam, chrom, start0, end0):
        if aln.reference_start > start0 or (aln.reference_end or 0) < end0:
            pass
        seq = aln.query_sequence
        ref_pos = aln.reference_start
        qi = 0
        for op, l in (aln.cigartuples or []):
            if op == 5:
                continue
            if op == 4:
                qi += l
                continue
            if op in (2, 3):
                ref_pos += l
                continue
            if op in (0, 7, 8):
                for k in range(l):
                    rp = ref_pos + k
                    if start0 <= rp < end0:
                        counts[rp][seq[qi + k].upper()] = counts[rp].get(seq[qi + k].upper(), 0) + 1
                ref_pos += l
                qi += l
            elif op == 1:
                qi += l
    consensus = ""
    for p in range(start0, end0):
        c = counts[p]
        consensus.append if False else None
        best = max(c.items(), key=lambda kv: kv[1]) if c else ("N", 0)
        consensus = consensus + best[0]
    return consensus, counts


report = {"variant_id": "VAR0081", "locus": f"{CHROM}:{POS1}"}

for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    reads = fetch_region_reads(bam, CHROM, POS0 - 150, POS0 + 151)
    # reference context from consensus (only for tumor; normal region identical)
    ctx_start, ctx_end = POS0 - 10, POS0 + 11
    refseq_ctx, ctx_counts = get_context(bam, CHROM, ctx_start, ctx_end)

    alt_reads, ref_reads, other_reads = [], [], []
    for aln in reads:
        base, bq = base_at(aln, POS0)
        if base is None:
            continue
        rec = dict(
            qname=aln.query_name, flag=aln.flag,
            start=int(aln.reference_start), end=int(aln.reference_end or 0),
            rev=bool(aln.is_reverse), mapq=int(aln.mapping_quality), bq=bq,
            base=base,
            mate_start=(int(aln.next_reference_start) if aln.next_reference_start >= 0 else None),
            mate_rev=bool(aln.mate_is_reverse),
            cigar=aln.cigarstring,
            pair_proper=bool(aln.is_proper_pair),
            tlen=int(aln.template_length or 0),
        )
        offs = offsets_of(aln, POS0)
        if offs:
            rec["off_left"], rec["off_right"], rec["qlen"] = offs
        else:
            rec["off_left"] = rec["off_right"] = rec["qlen"] = None
        if base == ALT:
            alt_reads.append(rec)
        elif base == REF:
            ref_reads.append(rec)
        else:
            other_reads.append(rec)

    # fragment identity: same template? group by (qname) -- two mates of one fragment share qname
    alt_qnames = [r["qname"] for r in alt_reads]
    n_alt_reads = len(alt_reads)
    n_alt_frags_by_qname = len(set(alt_qnames))
    # mates supporting alt for the same qname
    dup_qnames = sorted({q for q in alt_qnames if alt_qnames.count(q) > 1})

    # mismatch profiles of alt reads over +/-100bp
    reg_start, reg_end = POS0 - 100, POS0 + 101
    refseq_reg, _ = get_context(bam, CHROM, reg_start, reg_end)
    profiles = []
    for r in alt_reads:
        aln = None
        for a in reads:
            if a.query_name == r["qname"] and a.flag == r["flag"]:
                aln = a
                break
        mms = mismatches_vs_ref(aln, refseq_reg, reg_start) if aln else []
        mm_not_alt = [p for p in mms if p != POS0]
        profiles.append(dict(qname=r["qname"], start=r["start"], rev=r["rev"],
                             n_mm_other=len(mm_not_alt),
                             mm_positions=mm_not_alt[:20]))

    # window pileup: alt & other counts per position +/-50, plus per-strand
    win = {}
    for p in range(POS0 - 50, POS0 + 51):
        win[p] = dict(alt_f=0, alt_r=0, oth_f=0, oth_r=0, ref_f=0, ref_r=0, depth=0)
    for aln in reads:
        seq = aln.query_sequence
        ref_pos = aln.reference_start
        qi = 0
        for op, l in (aln.cigartuples or []):
            if op == 5:
                continue
            if op == 4:
                qi += l
                continue
            if op in (2, 3):
                ref_pos += l
                continue
            if op in (0, 7, 8):
                for k in range(l):
                    rp = ref_pos + k
                    if rp in win:
                        b = seq[qi + k].upper()
                        key_f = ("alt_%s" % ("f" if not aln.is_reverse else "r")) if b == ALT else (
                            ("ref_%s" % ("f" if not aln.is_reverse else "r")) if b == REF else
                            ("oth_%s" % ("f" if not aln.is_reverse else "r")))
                        win[rp][key_f] = win[rp][key_f] + 1
                        win[rp]["depth"] += 1
                ref_pos += l
                qi += l
            elif op == 1:
                qi += l

    # ref-read end-distance distribution (fwd only) for comparison with alt reads
    ref_fwd_ed, ref_rev_ed = [], []
    for r in ref_reads:
        if r["off_left"] is None:
            continue
        ed = min(r["off_left"], r["off_right"])
        (ref_fwd_ed if not r["rev"] else ref_rev_ed).append(ed)
    alt_ed = [min(r["off_left"], r["off_right"]) for r in alt_reads if r["off_left"] is not None]

    # distribution of alt-left offset
    alt_offs = [(r["start"], r["off_left"], r["off_right"], r["qlen"], r["bq"], r["mapq"], r["rev"]) for r in alt_reads]

    def dist(vals):
        vals2 = [v for v in vals if v is not None]
        if not vals2:
            return None
        return dict(n=len(vals2), med=st.median(vals2), min=min(vals2), max=max(vals2))

    report[tag] = dict(
        n_alt_reads=n_alt_reads, n_alt_fragments_by_qname=n_alt_frags_by_qname,
        alt_qnames_multi=dup_qnames,
        alt_read_names=alt_qnames,
        context_ctx10=refseq_ctx,
        alt_reads=alt_reads,
        ref_read_end_dist=dict(fwd=dist(ref_fwd_ed), rev=dist(ref_rev_ed)),
        near_end_lt10_ref_fwd=sum(1 for v in ref_fwd_ed if v < 10),
        ref_fwd_n=len(ref_fwd_ed),
        alt_end_dist_lt10=sum(1 for v in alt_ed if v < 10),
        alt_n=len(alt_ed),
        mismatch_profiles=profiles,
        window=win,
        other_reads_detail=[
            dict(qname=r["qname"], base=r["base"], bq=r["bq"], mapq=r["mapq"], rev=r["rev"])
            for r in other_reads],
        ref_fwd_start_ends=[(r["start"], r["end"]) for r in ref_reads if not r["rev"]],
        alt_start_ends=[(r["start"], r["end"]) for r in alt_reads],
    )
    bam.close()

with open(OUT, "w") as fh:
    json.dump(report, fh, indent=2, default=str)
print("wrote", OUT)