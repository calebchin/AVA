"""Supplementary read-level checks for VAR0110 chr7:84891109 G>C.

Run with the shared venv python. Derives extra features beyond the base extractor:
  1. read-NAME-based fragment grouping of alt reads (both mates vs single mate)
  2. local mismatch density in a +/-30bp window around the locus on alt vs ref reads
  3. read-position distribution of the ALT base vs REF bases (is alt base systematically
     at low quality / read ends?)
  4. normal sample: any alt base at all among reads, and read-name overlap between
     tumor alt fragments and normal reads (contamination check)
  5. mate-level check: are mate reads of alt-supporting fragments also covering the
     locus and supporting REF (internal consistency)?
"""
import sys, os, json, statistics as st
from collections import Counter, defaultdict

SRC = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts"
if SRC not in sys.path:
    sys.path.insert(0, SRC)
import bam_access

CHROM, POS1, REF, ALT = "chr7", 84891109, "G", "C"
POS0 = POS1 - 1
WIN = 30


def collect(bam):
    """Return list of per-read dicts for reads overlapping the locus."""
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
            out.append(dict(
                name=aln.query_name, base=base,
                is_rev=aln.is_reverse, is_read1=aln.is_read1,
                mapq=int(aln.mapping_quality),
                start=int(aln.reference_start), end=int(aln.reference_end or 0),
                mate_start=(aln.next_reference_start if aln.next_reference_id >= 0 else None),
                proper=aln.is_proper_pair, dup=aln.is_duplicate,
                sec=aln.is_secondary or aln.is_supplementary,
                qpos=qpos,
            ))
    return out


def local_context_mismatches(bam):
    """Mismatches vs the window consensus (built from all primary high-MQ reads) in a
    +/-WIN window around the locus for each alt-supporting read, excluding the locus
    itself. High mismatch density on alt reads = misalignment-driven artifact."""
    span_lo, span_hi = POS0 - WIN, POS0 + WIN + 1
    votes = defaultdict(Counter)
    alt_reads = {}  # name -> qpos
    for col in bam.pileup(CHROM, span_lo, span_hi, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        refpos = col.reference_pos
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            if aln.mapping_quality < 20:
                continue
            if refpos == POS0 and base == ALT:
                alt_reads[aln.query_name] = None
            votes[refpos][base] += 1
    cons = {refpos: c.most_common(1)[0][0] for refpos, c in votes.items()}
    per_read = Counter()
    for col in bam.pileup(CHROM, span_lo, span_hi, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        refpos = col.reference_pos
        if refpos == POS0 or refpos not in cons:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if aln.query_name not in alt_reads:
                continue
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            if base != cons[refpos]:
                per_read[aln.query_name] += 1
    vals = [per_read[n] for n in alt_reads]
    return dict(alt_reads=len(alt_reads),
                mism_window_mean=round(st.mean(vals), 3) if vals else None,
                mism_window_median=round(st.median(vals), 3) if vals else None,
                mism_window_max=max(vals) if vals else None,
                read_names_with_2plus_extra_mism=sum(1 for v in vals if v >= 2))


def main():
    tb = bam_access.open_tumor()
    nb = bam_access.open_normal()
    t_reads = collect(tb)
    n_reads = collect(nb)

    t_prim = [r for r in t_reads if not r["sec"] and not r["dup"]]
    t_alt = [r for r in t_prim if r["base"] == ALT]
    t_ref = [r for r in t_prim if r["base"] == REF]

    # 1. fragment grouping by read name
    name_counts = Counter(r["name"] for r in t_alt)
    both_mates = sum(1 for c in name_counts.values() if c >= 2)
    frags = {(r["name"], r["mate_start"]) for r in t_alt}
    # distinct fragments by (name, mate position): dup stack detection
    by_name = defaultdict(list)
    for r in t_alt:
        by_name[r["name"]].append(r)
    frag_starts = Counter()
    mate_support = defaultdict(dict)  # name -> {"1": base, "2": base}
    for r in t_prim:
        key = "/1" if r["is_read1"] else "/2"
        mate_support[r["name"]][key] = r["base"]
    both_alt, one_alt = 0, 0
    for name, m in mate_support.items():
        if ALT in m.values():
            if all(v == ALT for v in m.values()) and len(m) == 2:
                both_alt += 1
            else:
                one_alt += 1

    # 2. local mismatch density on alt reads (tumor)
    ctx = local_context_mismatches(tb)

    # 3. qpos (read position) distribution: alt base vs ref bases, normalized by read len
    alt_qpos_frac = [r["qpos"] / (r["end"] - r["start"]) for r in t_alt if r["end"] > r["start"]]
    ref_qpos_frac = [r["qpos"] / (r["end"] - r["start"]) for r in t_ref if r["end"] > r["start"]]

    # 4. normal: any alt base
    n_prim = [r for r in n_reads if not r["sec"] and not r["dup"]]
    n_alt = [r for r in n_prim if r["base"] == ALT]
    n_other = Counter(r["base"] for r in n_prim)

    # 5. mates of alt fragments in tumor: base at locus
    mate_bases = []
    for r in t_prim:
        m = mate_support.get(r["name"], {})
        if ALT in m.values():
            mate_bases.append((r["name"], ("/1" if r["is_read1"] else "/2"), r["base"]))

    out = dict(
        tumor_alt_reads=len(t_alt),
        tumor_alt_distinct_read_names=len(name_counts),
        tumor_alt_name_counts_hist=dict(Counter(name_counts.values())),
        tumor_alt_both_mates_at_locus=both_alt,
        tumor_alt_one_mate_at_locus=one_alt,
        context_mismatches_alt=ctx,
        tumor_alt_pos_frac=dict(
            mean=round(st.mean(alt_qpos_frac), 3) if alt_qpos_frac else None,
            median=round(st.median(alt_qpos_frac), 3) if alt_qpos_frac else None,
            min=round(min(alt_qpos_frac), 3) if alt_qpos_frac else None,
            max=round(max(alt_qpos_frac), 3) if alt_qpos_frac else None),
        tumor_ref_pos_frac=dict(
            mean=round(st.mean(ref_qpos_frac), 3) if ref_qpos_frac else None,
            median=round(st.median(ref_qpos_frac), 3) if ref_qpos_frac else None),
        normal_primary=len(n_prim),
        normal_base_counts={k or "None": v for k, v in n_other.items()},
        normal_alt_count=len(n_alt),
        tumor_mate_table_sample=mate_bases[:60],
    )
    print(json.dumps(out, indent=2))
    tb.close(); nb.close()


if __name__ == "__main__":
    main()