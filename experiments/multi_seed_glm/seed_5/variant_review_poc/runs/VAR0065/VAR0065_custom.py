#!/usr/bin/env python
"""Custom read-level views for VAR0065 chr1:12700623 G>T (round 2).
- Parse MD tags directly for mismatch positions within +/-60bp of the site.
- Reconstruct local reference context from ref reads.
- Count, for every read in a +/-150bp window (tumor and normal), mismatches and
  the multiset of alternative haplotypes / mismatch patterns, to see whether the
  clustered mismatches on alt reads have any counterpart elsewhere.
- Check mates of alt reads.
Run from THIS dir; imports shared bam_access from the scripts dir."""
import os, sys, statistics as st
from collections import Counter
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr1", 12700623, "G", "T"
POS0 = POS1 - 1
W = 60


def md_mismatches(aln):
    """Return list of (refpos1, ref_base, read_base) substitution mismatches from MD."""
    out = []
    try:
        md = aln.get_tag("MD")
    except KeyError:
        return out
    # walk cigar to map ref offsets -> query offsets
    rp = 0  # ref offset within read span
    qp = 0  # query offset
    mm_by_refoffset = {}
    num = ""
    i = 0
    # Build refoffset(refpos within read)->querypos map for M/=  parts
    ops = []
    for op, l in (aln.cigartuples or []):
        ops.append((op, l))
    # parse MD with cursor over cigar
    cig_ptr = 0
    r_off = 0  # ref offset consumed
    q_off = 0  # query offset consumed
    mism = []
    # simpler: get_aligned_pairs(with_seq=False) for M blocks won't give ref base w/o fasta.
    # Use MD tokens aligned to cigar step by step:
    toks = []
    j = 0
    md = str(md)
    while j < len(md):
        if md[j].isdigit():
            k = j
            while k < len(md) and md[k].isdigit():
                k += 1
            toks.append(("M", int(md[j:k])))
            j = k
        else:
            if md[j] == "^":
                k = j + 1
                while k < len(md) and md[k].isalpha():
                    k += 1
                toks.append(("D", md[j + 1:k]))
                j = k
            else:
                k = j
                while k < len(md) and not (md[k].isdigit() or md[k] == "^"):
                    k += 1
                for c in md[j:k]:
                    toks.append(("SUB", c))
                j = k
    # now walk MD tokens and cigar simultaneously over consumed ref/query
    ti = 0
    ri = 0  # ref offset inside aligned span
    qi = 0  # query offset inside aligned span
    # build per-block: iterate cigar ops; M ops consume MD M/SUB tokens and ref+query
    cigar_seq = []  # (refpos_offset, qpos, type, refbase)
    r_off = 0
    q_off = 0
    for token_i in range(len(toks)):
        typ, val = toks[token_i]
        if typ == "M":
            for _ in range(val):
                cigar_seq.append((r_off, q_off, "M", None))
                r_off += 1
                q_off += 1
        elif typ == "D":
            for c in val:
                cigar_seq.append((r_off, None, "D", c))
                r_off += 1
        elif typ == "SUB":
            # substitution consumes 1 ref + 1 query
            cigar_seq.append((r_off, q_off, "SUB", val))
            r_off += 1
            q_off += 1
    for r_off, q_off, typ, refb in cigar_seq:
        if typ != "SUB":
            continue
        refpos = aln.reference_start + r_off
        if abs(refpos - POS0) <= W:
            qb = aln.query_sequence[q_off].upper() if aln.query_sequence and q_off < len(aln.query_sequence) else "?"
            bq_ = int(aln.query_qualities[q_off]) if aln.query_qualities and q_off is not None and q_off < len(aln.query_qualities) else None
            endtag = "END" if (q_off < 10 or q_off > len(aln.query_sequence) - 10) else ""
            out.append((refpos + 1, refb, qb, bq_, endtag))
    # cigar indels
    if aln.cigartuples:
        for op, l in aln.cigartuples:
            if op in (1, 2):
                out.append((None, f"cigar_op{op}", str(l), None, ""))
    return out


def scan(bam, tag, deep=False):
    print(f"===== {tag} =====")
    alts, refs, others = [], [], []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary:
                continue
            qpos = pr.query_position
            base = aln.query_sequence[qpos].upper() if (qpos is not None and aln.query_sequence) else "?"
            if base == ALT:
                alts.append((aln, qpos))
            elif base == REF:
                refs.append((aln, qpos))
            else:
                others.append((aln, qpos, base))

    print(f"site: alt={len(alts)} ref={len(refs)} other={len(others)}")
    for aln, qpos, base in others:
        print(f"  OTHER base {base}: {aln.query_name} mapq={aln.mapping_quality}")
    ref_nms = [int(a.get_tag('NM')) if a.has_tag('NM') else 0 for a, _ in refs]
    print(f"ref NM: mean={st.mean(ref_nms):.2f} median={st.median(ref_nms)} max={max(ref_nms)}")

    for aln, qpos in alts:
        nm = int(aln.get_tag('NM')) if aln.has_tag('NM') else None
        print(f"ALT {aln.query_name}: strand={'-' if aln.is_reverse else '+'} mapq={aln.mapping_quality} "
              f"bq@site={int(aln.query_qualities[qpos])} enddist={min(qpos, len(aln.query_sequence)-1-qpos)} "
              f"NM={nm} start={aln.reference_start+1} mate={aln.next_reference_start+1} "
              f"proper_pair={aln.is_proper_pair} dup={aln.is_duplicate}")
        for m in md_mismatches(aln):
            print(f"    mismatch/indel: {m}")

    # local ref context from ref reads (guard bounds)
    ctx = {d: Counter() for d in list(range(-10, 11))}
    for aln, qpos in refs:
        for p, q in aln.get_aligned_pairs(matches_only=True):
            if q is None or q >= len(aln.query_sequence) or p is None:
                continue
            refpos = aln.reference_start + p
            d = refpos - POS0
            if -10 <= d <= 10 and d != 0:
                ctx[d][aln.query_sequence[q].upper()] += 1
    cons = "".join(ctx[d].most_common(1)[0][0] if ctx[d] else "?" for d in range(-10, 11))
    print(f"consensus -10..+9 (idx10=site ref {REF}): {cons}")

    # deep: window-wide scan of every read covering site ±150, pattern census
    if deep:
        pat = Counter()
        for r in bam.fetch(CHROM, POS0 - 150, POS0 + 150):
            if r.is_unmapped or r.is_secondary or r.is_supplementary:
                continue
            ms = md_mismatches(r)
            # key: tuple of (refpos1, ref>read) mismatches near site
            key = tuple((m[0], f"{m[1]}>{m[2]}") for m in ms if m[0] is not None)
            if key:
                pat[(key, r.is_reverse)] += 1
        print(f"window mismatch-pattern census (reads with >=1 mismatch within +-{W}bp): {len(pat)} patterns")
        for (key, rev), n in pat.most_common(20):
            print(f"    n={n} rev={rev} mm={key}")


def main():
    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        scan(bam, tag, deep=True)
        bam.close()


if __name__ == "__main__":
    main()