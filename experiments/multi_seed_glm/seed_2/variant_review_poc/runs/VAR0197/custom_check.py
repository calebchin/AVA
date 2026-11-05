"""Derived features for VAR0197 (custom pass by this adjudicator, run-only scratch).

Adds to the base extractor output:
  1. local_mismatch_burden in +/-50bp window (any primary read base != column
     majority, counted per sample) -> detects a localized misalignment/damage region.
  2. alt fragment mate agreement at the site (both mates of a fragment present and
     both carrying ALT) -> independent molecule confirmation.
  3. alt-read read1/read2 x orientation breakdown -> OxoG-style orientation signature.
  4. alt-read variant offset within read (qpos/qlen), uniformity across reads.
Merges results into evidence.json under "derived".
Reads only the alignment files via the shared bam_access helper.
"""
import json, sys, os, collections, statistics as st

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr9", 134617418, "G", "T"
POS0 = POS1 - 1
WIN = 50
RUNDIR = os.path.dirname(os.path.abspath(__file__))


def site_reads(bam):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            out.append(dict(read=aln, base=base, qpos=qpos))
    return out


def window_mismatch_profile(bam):
    """Per-column: count primary reads with bq>=20, find majority base, count mismatches."""
    prof = []
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if p == POS0:
            continue
        counts = collections.Counter()
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                continue
            bq = aln.query_qualities[pr.query_position] if aln.query_qualities is not None else 0
            if bq < 20:
                continue
            counts[aln.query_sequence[pr.query_position].upper()] += 1
        if not counts:
            continue
        refb, refc = counts.most_common(1)[0]
        mism = sum(v for b, v in counts.items() if b != refb)  # reads disagreeing with majority
        if mism:
            prof.append(dict(pos=p + 1, ref_base=refb, depth=refc + mism, mismatch_reads=mism))
    return prof


def main():
    ev_path = os.path.join(RUNDIR, "evidence.json")
    with open(ev_path) as fh:
        ev = json.load(fh)

    derived = {}
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()

    # --- alt-read detail at site, tumor ---
    treads = site_reads(bt)
    alts = [r for r in treads if r["base"] == ALT]
    by_name = collections.defaultdict(list)
    for r in treads:
        by_name[r["read"].query_name].append(r)

    both_mate_alt = 0
    frag_with_mate = 0
    for r in alts:
        mates = [m for m in by_name.get(r["read"].query_name, []) if m["read"] is not r["read"]]
        if mates:
            frag_with_mate += 1
            if any(m["base"] == ALT for m in mates):
                both_mate_alt += 1

    orientation = collections.Counter()
    offsets = []
    for r in alts:
        aln = r["read"]
        rl = aln.query_length or len(aln.query_sequence)
        offsets.append(round(r["qpos"] / rl, 3))
        first = aln.is_read1
        orientation[f"{'read1' if first else 'read2'}_{'rev' if aln.is_reverse else 'fwd'}"] += 1

    # --- local mismatch burden, both samples ---
    tprof = window_mismatch_profile(bt)
    nprof = window_mismatch_profile(bn)
    t_mism_cols = [c for c in tprof if c["pos"] != POS1]
    n_mism_cols = [c for c in nprof if c["pos"] != POS1]

    # --- normal site detail for completeness (alt / other at site) ---
    nreads = site_reads(bn)
    n_alt = sum(1 for r in nreads if r["base"] == ALT)
    n_oth = sum(1 for r in nreads if r["base"] not in (REF, ALT))

    derived["tumor_alt_mate_support"] = dict(
        alt_fragments=len({r["read"].query_name for r in alts}),
        fragments_with_mate_also_at_site=frag_with_mate,
        fragments_both_mates_ALT=both_mate_alt)
    derived["tumor_alt_read_orientation"] = dict(orientation)
    derived["tumor_alt_variant_read_offset_frac"] = dict(
        n=len(offsets),
        mean=round(st.mean(offsets), 3) if offsets else None,
        min=min(offsets) if offsets else None,
        max=max(offsets) if offsets else None)
    derived["tumor_local_mismatch_cols_pm50bp"] = len(t_mism_cols)
    derived["tumor_local_mismatch_detail"] = t_mism_cols[:20]
    derived["normal_local_mismatch_cols_pm50bp"] = len(n_mism_cols)
    derived["normal_local_mismatch_detail"] = n_mism_cols[:20]
    derived["normal_alt_reads_via_custom_pass"] = n_alt
    derived["normal_other_base_reads_via_custom_pass"] = n_oth
    derived["note"] = ("derived features computed by this adjudicator's custom pass "
                       "(custom_check.py in this run dir) using the shared bam_access helper")

    bt.close(); bn.close()

    ev["derived"] = derived
    with open(ev_path, "w") as fh:
        json.dump(ev, fh, indent=2)

    print(json.dumps(derived, indent=2))


if __name__ == "__main__":
    main()