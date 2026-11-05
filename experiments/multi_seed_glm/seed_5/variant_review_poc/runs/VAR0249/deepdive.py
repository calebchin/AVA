#!/usr/bin/env python
"""Custom read-level deep dive for VAR0249 chr9:131328480 A>G.

Adds vs the shared extractor:
  - per-read CIGAR/length/mismatch-position detail for ALT reads (are the alts
    the ONLY mismatch, or is the read locally misaligned?)
  - end_dist distribution of REF reads (baseline for "end clustering")
  - mismatch/indel context in the reads overlapping the locus (nearby error)
  - mate identity check (same qname twice = overlap double-count)
"""
import os, sys, collections, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access
import pysam

POS1 = 131328480
POS0 = POS1 - 1
REF, ALT = "A", "G"
FLANK = 20  # window around variant to scan other mismatches

def mismatches(aln):
    """Per-read mismatches vs reference (substitutions) in [locus-FLANK, locus+FLANK],
    using MD if available else CIGAR alignment walk."""
    out = []
    seq = aln.query_sequence
    qual = aln.query_qualities
    refpos = aln.reference_start
    qpos = 0
    if aln.cigartuples is None:
        return out, None
    has_md = True
    try:
        aln.get_tag("MD")
    except KeyError:
        has_md = False
    for op, length in aln.cigartuples:
        if op == 0 or op == 7 or op == 8:  # M/=/X
            for i in range(length):
                if refpos >= POS0 - FLANK and refpos <= POS0 + FLANK:
                    if has_md:
                        pass  # filled below via MD path
                    out.append((refpos + 1, qpos))
                refpos += 1; qpos += 1
        elif op == 1:  # I
            if refpos >= POS0 - FLANK and refpos <= POS0 + FLANK:
                out.append(("ins@%d" % (refpos + 1), qpos))
            qpos += length
        elif op == 2 or op == 3:  # D/N
            if refpos + length >= POS0 - FLANK and refpos <= POS0 + FLANK:
                out.append(("del@%d(len%d)" % (refpos + 1, length), qpos))
            refpos += length
        elif op == 4:
            qpos += length
        elif op == 5:
            pass
        else:
            break
    # resolve bases/quals for substitutions using MD tag (authoritative mismatch list)
    md_mism = []
    if has_md:
        md = aln.get_tag("MD")
        rp = aln.reference_start
        num = ""
        i = 0
        while i < len(md):
            c = md[i]
            if c.isdigit():
                num += c; i += 1; continue
            if c == "^":
                j = i + 1
                while j < len(md) and md[j].isalpha():
                    j += 1
                rp += int(num or 0) + (j - i - 1)
                num = ""; i = j; continue
            # mismatch letter(s)
            n = int(num or 0)
            rp += n
            # qpos via linear: recompute by walking cigar up to rp -- simpler: use aln.get_reference_positions
            num = ""
            md_mism.append((rp + 1, c))
            rp += 1
            i += 1
        refpos_list = aln.get_reference_positions()
        pos2q = {p: k for k, p in enumerate(refpos_list)}
        resolved = []
        for r, b in md_mism:
            q = pos2q.get(r - 1)
            if q is None: continue
            qb = seq[q].upper()
            qqual = int(qual[q]) if qual is not None else None
            resolved.append((r, b, qb, qqual))
        return out, resolved
    return out, None


def examine(bam, name):
    print("=" * 90)
    print(name)
    alts, refs, others = [], [], []
    qnames_seen = collections.Counter()
    for col in bam.pileup("chr9", POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None:
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            rec = dict(qname=aln.query_name, base=base, bq=bq,
                       mapq=int(aln.mapping_quality), rev=aln.is_reverse,
                       start=aln.reference_start + 1,
                       end=aln.reference_end,
                       rlen=aln.reference_end - aln.reference_start,
                       end_dist=min(qpos, len(aln.query_sequence) - 1 - qpos),
                       nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
                       cigar=aln.cigarstring,
                       mate_start=(aln.next_reference_start + 1 if aln.next_reference_start >= 0 else None))
            qnames_seen[aln.query_name] += 1
            extras, mdm = mismatches(aln)
            rec["other_mism_in_window"] = [m for m in mdm if m[0] != POS1] if mdm else None
            rec["md_mism_all"] = mdm
            if base == ALT: alts.append(rec)
            elif base == REF: refs.append(rec)
            else: others.append(rec)
    print("qname dup (same read twice at site, overlap):",
          {k: v for k, v in qnames_seen.items() if v > 1} or "none")
    print("ALT reads (%d):" % len(alts))
    for r in sorted(alts, key=lambda x: x["start"]):
        print("  %s base=%s bq=%s mq=%s strand=%s start=%d end=%d rlen=%d end_dist=%d NM=%s cig=%s mate=%s" %
              (r["qname"], r["base"], r["bq"], r["mapq"], "-" if r["rev"] else "+",
               r["start"], r["end"], r["rlen"], r["end_dist"], r["nm"], r["cigar"], r["mate_start"]))
        if r["md_mism_all"]:
            print("     mismatches vs ref: %s   (other in window: %s)" %
                  (r["md_mism_all"], r["other_mism_in_window"] or "NONE"))
    print("OTHER-base reads (%d):" % len(others))
    for r in others:
        print("  %s base=%s bq=%s mq=%s strand=%s start=%d end_dist=%d NM=%s cig=%s" %
              (r["qname"], r["base"], r["bq"], r["mapq"], "-" if r["rev"] else "+",
               r["start"], r["end_dist"], r["nm"], r["cigar"]))
        if r["md_mism_all"]:
            print("     mismatches vs ref: %s" % (r["md_mism_all"],))
    rd = [r["end_dist"] for r in refs]
    rd.sort()
    print("REF end_dist: n=%d mean=%.1f median=%s frac<=8=%s frac<=30=%s" %
          (len(rd), st.mean(rd), st.median(rd),
           round(sum(1 for d in rd if d <= 8) / len(rd), 3),
           round(sum(1 for d in rd if d <= 30) / len(rd), 3)))
    print("REF alt-base observation: none expected")
    return alts, refs

tb = bam_access.open_tumor()
nb = bam_access.open_normal()
ta, tr = examine(tb, "TUMOR")
na, nr = examine(nb, "NORMAL")

# normal alt-read lookalike comparison: distribution of NM among normal ref reads
print("=" * 90)
print("NORMAL ref-read NM distribution:", collections.Counter(
    int(r["nm"]) for r in nr).most_common())

# strand-consistency: do tumor alt reads' mates also overlap or support? print mate region
print("TUMOR alt fragment starts:", sorted(r["start"] for r in ta))
print("TUMOR alt CIGARs distinct:", collections.Counter(r["cigar"] for r in ta))