"""Deep per-read view for VAR0319 chr7:150016450 A>C.
For each ALT read (and a sample of REF reads) list:
  read name, strand, MQ, NM, qpos of variant, read length, mate info,
  and the full list of mismatches (position, ref->query base) against the reference.
Also report per-cycle (query position) distribution of the alt base.
"""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr7", 150016450, "A", "C"
pos0 = POS1 - 1


def mismatches(aln):
    """List (ref_pos_1based, ref_base, read_base, read_bq) for every mismatch."""
    out = []
    try:
        var_pos = aln.get_reference_positions().index(pos0)
    except Exception:
        return out, None
    seq = aln.query_sequence
    ref_f = aln.get_reference_sequence if False else None
    for (rpos, qpos) in aln.get_aligned_pairs(matches_only=True, with_seq=False):
        pass
    # build ref sequence from reference? use get_aligned_pairs with_seq=True
    qbase = seq[pos0 - aln.reference_start] if seq is not None else None
    res = []
    try:
        for (q, r, rb) in aln.get_aligned_pairs(with_seq=True, matches_only=False):
            if r is None or q is None:
                continue
            if rb.upper() != seq[q].upper():
                res.append((r + 1, rb.upper(), seq[q].upper(),
                            int(aln.query_qualities[q]) if aln.query_qualities else None))
    except Exception as e:
        return [("ERR", str(e))], pos0 - aln.reference_start
    return res, pos0 - aln.reference_start


def collect(bam, label):
    print(f"===== {label} =====")
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            if base not in (REF, ALT):
                continue
            mm, _ = mismatches(aln)
            strand = "-" if aln.is_reverse else "+"
            # cycle position of the variant base (1-based from read start, pre-revcomp)
            print(f"{label} {base} {aln.query_name} strand={strand} MQ={aln.mapping_quality} "
                  f"NM={aln.get_tag('NM') if aln.has_tag('NM') else '?'} "
                  f"qpos={qpos}/{len(aln.query_sequence)} bq={aln.query_qualities[qpos]} "
                  f"start={aln.reference_start + 1} end={aln.reference_end} "
                  f"mate_start={getattr(aln, 'next_reference_start', None) + 1} "
                  f"tlen={aln.template_length}")
            for m in mm:
                if m[0] != "ERR" and m[0] == POS1:
                    continue
                print(f"    MM: ref{m[0]} {m[1]}>{m[2]} bq={m[3]}")


collect(bam_access.open_tumor(), "TUMOR")
collect(bam_access.open_normal(), "NORMAL")