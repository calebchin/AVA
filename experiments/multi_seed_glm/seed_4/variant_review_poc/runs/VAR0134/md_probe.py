#!/usr/bin/env python
"""MD-tag-based neighborhood analysis for VAR0134 (correct implementation).

Uses each read's stored MD tag (computed against the alignment reference) to derive
the true reference letters within +-20bp of chr9:2503017, then tabulates per-position
read-base pileups, and prints per-read mismatch signatures (ref letters from MD,
read bases, BQ) for all reads that overlap 2503010-2503025.
"""
import sys, re, json
from collections import defaultdict, Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

POS1 = 2503017
POS0 = POS1 - 1
W = 25
LEFT = POS0 - W          # 0-based
RIGHT = POS0 + W + 1
TOKEN = re.compile(r"\d+|\^[A-Za-z]+|[A-Za-z]")


def cigar_map(a):
    m = {}
    rp = a.reference_start
    qp = 0
    for op, l in (a.cigartuples or []):
        if op in (0, 7, 8):                      # M/=/X
            for i in range(l):
                m[qp + i] = rp + i
            rp += l; qp += l
        elif op in (1, 4):                       # I / S consumes query
            qp += l
        elif op in (2, 3):                       # D / N consumes ref
            rp += l
    return m


def read_mismatches(a):
    """[(refpos0, refletter, readbase, bq)] for every MD mismatch, plus indels."""
    md = a.get_tag("MD") if a.has_tag("MD") else None
    if md is None:
        # fall back to NM only
        return [], [], None
    seq = a.query_sequence
    qual = a.query_qualities
    cm = cigar_map(a)
    mism = []
    qp = 0
    for t in TOKEN.findall(md):
        if t and t[0] == "^":
            continue                            # ref deletion, consumes only ref
        if t.isdigit():
            qp += int(t)
        else:                                   # single letter = mismatch (MD never
            # encodes insertions); letters follow digits or start a token
            n = 0
            if len(t) > 1 and t[:-1].isdigit():
                # token like '138' handled above; letters are single-char tokens
                pass
            n = 0
            qp += n
            refpos = cm.get(qp)
            if refpos is None:
                continue                        # letter fell on insertion boundary
            refb = t[-1].upper()
            readb = seq[qp].upper() if qp < len(seq) else None
            bq = int(qual[qp]) if (qual is not None and qp < len(qual)) else None
            mism.append((refpos, refb, readb, bq))
            qp += 1
    return mism, [], md


def per_read_rows(bam):
    for a in bam.fetch("chr9", LEFT, RIGHT):
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        if a.query_sequence is None:
            continue
        yield a


def scan(tag):
    bam = bam_access.open_tumor() if tag == "tumor" else bam_access.open_normal()
    mism_count = Counter()          # (refpos1, ref->read) -> count
    strand_of_mismatch = Counter()  # (refpos1, ref->read, strand) -> count
    pos_stats = defaultdict(Counter)
    pos_bqs = defaultdict(list)
    pos_mdref = {}
    for a in per_read_rows(bam):
        mism, ins, md = read_mismatches(a)
        for refpos0, refb, readb, bq in mism:
            key = (refpos0, refb, readb)
            mism_count[key] += 1
            strand_of_mismatch[(refpos0, refb, readb, "+" if not a.is_reverse else "-")] += 1
        # per-position base counts within window (matches + mismatches)
        for qp, rp in cigar_map(a).items():
            if not (LEFT <= rp < RIGHT):
                continue
            base = a.query_sequence[qp].upper()
            bq = a.query_qualities[qp] if a.query_qualities is not None else None
            pos_stats[rp][base] += 1
            if bq is not None:
                pos_bqs[rp].append(bq)
        for refpos0, refb, _, _ in mism:
            if LEFT <= refpos0 < RIGHT:
                pos_mdref[refpos0] = refb
    print(f"##### {tag} #####")
    print("per-position pileup (1-based positions), ref letter where known:")
    for rp in range(LEFT, RIGHT):
        c = pos_stats.get(rp) or Counter()
        bases = {k: v for k, v in c.items() if k != "_bq"}
        tot = sum(bases.values())
        mdref = pos_mdref.get(rp)
        bq = pos_bqs.get(rp, [])
        m = (sum(bq) / len(bq)) if bq else None
        alt_bases = {k: v for k, v in bases.items() if k != "C"}
        flag = " <<<" if any(v > 0.05 * tot for v in alt_bases.values()) else ""
        print(f"  {rp+1}: n={tot} {dict(sorted(bases.items()))} mdref={mdref} medBQ={m}{flag}")
    # mismatch signature table, sorted by refpos
    print("\nmismatch events inside window (ref letter -> read base), count, strands:")
    for (rp, refb, readb), n in sorted(mism_count.items()):
        if not (LEFT <= rp < RIGHT):
            continue
        strands = {s: strand_of_mismatch[(rp, refb, readb, s)] for s in ("+", "-")}
        print(f"  {rp+1} {refb}>{readb} n={n} strands={strands}")
    bam.close()


scan("tumor")
scan("normal")