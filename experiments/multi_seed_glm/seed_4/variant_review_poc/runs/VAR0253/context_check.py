#!/usr/bin/env python
"""VAR0253 custom context checks (my scratch copy; not the shared extractor).

Adds, read-level only:
  - full per-read detail for every read overlapping the locus (cigar, mate coords,
    read group / barcode-ish tags if present)
  - mate-read concordance: does the mate of each alt-supporting read also show ALT
    at this locus (strong real-variant evidence) or REF/absent (discordant -> artifact)?
  - 10bp read-side sequence context around the variant base per alt read
  - neighbor-mismatch scan +/-25bp: positions other than the candidate where the
    alt-read family (or any small read subset) shows non-reference bases
  - overall forward-strand fraction at the locus
"""
import json, os, sys, collections
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access  # shared read-only helper

CHROM = "chr21"
POS1 = 13115661          # 1-based candidate position
POS0 = POS1 - 1
REF, ALT = "T", "G"
FLANK = 25

f_tum = bam_access.open_tumor()
f_nor = bam_access.open_normal()


def read_context(aln, qpos, width=10):
    s = aln.query_sequence
    if s is None or qpos is None:
        return None
    lo, hi = max(0, qpos - width), min(len(s), qpos + width + 1)
    return s[lo:qpos] + "[" + s[qpos] + "]" + s[qpos + 1:hi]


def mate_base(f, aln, pos0):
    """Fetch the mate read and report its base at pos0 (None if it doesn't cover)."""
    try:
        mstart = aln.next_reference_start
    except Exception:
        return None
    if mstart is None or mstart < 0:
        return None
    mate_name = aln.query_name
    for m in f.fetch(CHROM, mstart, mstart + 1):
        if m.query_name != mate_name:
            continue
        if m.reference_end is None:
            continue
        if not (m.reference_start <= pos0 < m.reference_end):
            return "no_overlap"
        for qp, p in m.get_aligned_pairs(with_seq=False):
            if p == pos0 and qp is not None:
                return m.query_sequence[qp].upper() if m.query_sequence else None
        return "del_or_skip"
    return "mate_unmapped_or_absent"


def per_read(f, label):
    out = []
    for aln in f.fetch(CHROM, POS0, POS0 + 1):
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
            continue
        refpos = aln.reference_start
        aln_pairs = None
        base = None
        qp = None
        end = aln.reference_end
        if end is not None and aln.reference_start <= POS0 < end:
            pairs = aln.get_aligned_pairs()
            for p, pos in pairs:
                if pos == POS0 and p is not None:
                    qp = p
                    break
            if qp is None:
                base = "del_or_skip"
            else:
                base = aln.query_sequence[qp].upper() if aln.query_sequence else None
        tags = []
        for t in ("NM", "MD", "RG", "XA", "SA"):
            try:
                tags.append((t, aln.get_tag(t)))
            except KeyError:
                pass
        out.append(dict(
            name=aln.query_name, start=aln.reference_start, strand="-" if aln.is_reverse else "+",
            mapq=int(aln.mapping_quality), base=base, cigar=aln.cigarstring,
            end_dist=(min(qp, aln.query_length - 1 - qp) if base not in (None, "del_or_skip") and qp is not None else None),
            mstart=aln.next_reference_start, mrev=aln.mate_is_reverse,
            tags=tags,
        ))
    return out


tum = per_read(f_tum, "tumor")
nor = per_read(f_nor, "normal")

# alt reads = tumor reads with base G at the locus
alt_reads = [r for r in tum if r["base"] == ALT]
print(f"TUMOR reads overlapping locus (primary, non-dup/sec/supp): {len(tum)}")
print(f"ALT (+ strand) reads: {len(alt_reads)}")

for r in alt_reads:
    # find actual AlignmentFile record again for context/mate
    for aln in f_tum.fetch(CHROM, POS0, POS0 + 1):
        if aln.query_name == r["name"] and (aln.is_reverse == (r["strand"] == "-")):
            qp = None
            if aln.reference_start <= POS0 < (aln.reference_end or 0):
                for p, pos in aln.get_aligned_pairs():
                    if pos == POS0 and p is not None:
                        qp = p
                        break
            ctx = read_context(aln, qp) if qp is not None else None
            mb = mate_base(f_tum, aln, POS0)
            print(json.dumps(dict(name=r["name"], start=r["start"], strand=r["strand"],
                                  mapq=r["mapq"], cigar=r["cigar"], tags=r["tags"],
                                  ctx=ctx, mate_base=mb,
                                  mate_start=r["mstart"], mate_rev=r["mrev"])))

# forward-strand fraction among all overlapping tumor reads
fwd = sum(1 for r in tum if r["strand"] == "+")
print(f"TUMOR forward-strand fraction among overlapping reads: {fwd}/{len(tum)} = {fwd/max(1,len(tum)):.2f}")

# neighbor mismatch scan +/-FLANK: per-position alt-base counts (consensus ref from majority)
span = (POS0 - FLANK, POS0 + FLANK + 1)
for label, f in (("TUMOR", f_tum), ("NORMAL", f_nor)):
    counts = collections.defaultdict(collections.Counter)
    for aln in f.fetch(CHROM, span[0], span[1]):
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
            continue
        if aln.reference_end is None:
            continue
        for p, pos in aln.get_aligned_pairs():
            if pos is not None and span[0] <= pos < span[1] and p is not None and aln.query_sequence:
                counts[pos][aln.query_sequence[p].upper()] += 1
    interesting = []
    for pos in sorted(counts):
        c = counts[pos]
        tot = sum(c.values())
        if tot < 10:
            continue
        top, ntop = c.most_common(1)[0]
        for b, nb in c.most_common():
            if b != top and nb / tot >= 0.05:
                interesting.append((pos + 1, b, nb, tot, round(nb / tot, 3)))
    tag = "CANDIDATE" if POS0 in counts else ""
    print(f"{label} neighbor nonmajority calls >=5% (pos,base,count,depth,frac): {interesting}")