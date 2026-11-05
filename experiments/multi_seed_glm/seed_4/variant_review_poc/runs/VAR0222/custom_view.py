import os, sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr1", 183067824, "G", "T"
POS0 = POS1 - 1

def inspect(bam, label):
    b = bam
    col = None
    for c in b.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if c.reference_pos == POS0:
            col = c
    rows = []
    for pr in col.pileups:
        a = pr.alignment
        qpos = pr.query_position
        rec = dict(name=a.query_name, flag=a.flag, mate=(-1 if not a.is_paired else (1 if a.is_read1 else 2)),
                   rev=a.is_reverse, mapq=a.mapping_quality,
                   start=a.reference_start, end=a.reference_end, cigar=a.cigarstring if a.cigarstring else None)
        if qpos is not None and a.query_sequence is not None:
            rec["base"] = a.query_sequence[qpos].upper()
            rec["bq"] = None if a.query_qualities is None else int(a.query_qualities[qpos])
            rec["end_dist"] = min(qpos, len(a.query_sequence) - 1 - qpos)
            # local mismatch context: bases differing from ref within +/-5bp
            near = []
            for it in a.pairs:
                if it[0] and it[1] is not None and abs(it[1] - POS0) <= 5 and it[1] != POS0:
                    qb = a.query_sequence[it[0]].upper()
                    if qb != REF and qb in "ACGT":
                        d = it[1] - POS0
                        near.append(f"{REF}->{qb}@{d:+d}")
            rec["mism_near"] = near
            try:
                rec["nm"] = int(a.get_tag("NM"))
            except KeyError:
                rec["nm"] = None
        else:
            rec["base"] = None
        rows.append(rec)
    alt_rows = [r for r in rows if r.get("base") == ALT]
    ref_rows = [r for r in rows if r.get("base") == REF]
    out = dict(label=label, n=len(rows), alt_reads=[], ref_summary={})
    for r in alt_rows:
        out["alt_reads"].append(r)
    ref_nm = [r["nm"] for r in ref_rows if r["nm"] is not None]
    ref_nm.sort()
    n = len(ref_nm)
    out["ref_summary"]["nm"] = dict(n=n, min=ref_nm[:3], max=ref_nm[-3:])
    out["ref_summary"]["nm_ge2"] = sum(1 for x in ref_nm if x >= 2)
    out["ref_summary"]["nm_ge4"] = sum(1 for x in ref_nm if x >= 4)
    # alt mate composition: which mate of the fragment sees the alt?
    out["alt_pairs"] = []
    for i, r1 in enumerate(alt_rows):
        for r2 in alt_rows:
            if r1 is r2:
                continue
            try:
                m1 = b.mate(r2["name_index"] if False else pysam.AlignedSegment())
            except Exception:
                pass
            break
    return out

# Print per-alt-read full details + surrounding bases from tumor reads: check if
# fragment pairs contradict each other (overlap disagreement).
def dump_alt_reads(bam):
    print("=== TUMOR alt reads (full) ===")
    for c in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                        max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if c.reference_pos != POS0:
            continue
        for pr in c.pileups:
            a = pr.alignment
            qpos = pr.query_position
            if qpos is None or a.query_sequence is None:
                continue
            if a.query_sequence[qpos].upper() != ALT:
                continue
            mate = -1 if not a.is_paired else (1 if a.is_read1 else 2)
            print(f"name={a.query_name} mate=R{mate} rev={a.is_reverse} mapq={a.mapping_quality} "
                  f"bq={a.query_qualities[qpos]} end_dist={min(qpos, len(a.query_sequence)-1-qpos)} "
                  f"cigar={a.cigarstring} nm={a.get_tag('NM') if a.has_tag('NM') else '?'} "
                  f"start={a.reference_start} seq_around={[a.query_sequence[max(0,qpos-2):qpos+3]]}")

def mate_check(bam):
    """For each alt fragment, fetch its mate and see what the mate supports at the site."""
    print("=== mate consistency ===")
    alt_reads = []
    for c in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                        max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if c.reference_pos != POS0:
            continue
        for pr in c.pileups:
            a = pr.alignment
            if pr.query_position is None or a.query_sequence is None:
                continue
            if a.query_sequence[pr.query_position].upper() == ALT:
                alt_reads.append(a)
    for a in alt_reads:
        try:
            m = bam.mate(a)
        except ValueError:
            print(f"{a.query_name}: no mate record")
            continue
        qpos = m.query_position if m.query_position is not None else None
        base = bq = None
        # find reference pos in mate manually
        for pr, refp in zip(range(len(m.query_sequence)), []):
            pass
        refp = a.next_reference_start
        base = None
        if m.query_sequence is not None and m.cigarstring is not None:
            # resolve query index for POS0
            qidx = None
            rpos = m.reference_start
            qi = 0
            for op, ln in m.cigartuples:
                if op in (0, 7, 8):
                    if rpos <= POS0 < rpos + ln:
                        qidx = qi + (POS0 - rpos)
                        break
                    rpos += ln; qi += ln
                elif op in (2, 3):
                    rpos += ln
                elif op in (1, 4):
                    qi += ln
            if qidx is not None:
                base = m.query_sequence[qidx].upper()
                bq = int(m.query_qualities[qidx])
        print(f"{a.query_name}: mate rev={m.is_reverse} mapq={m.mapping_quality} base={base} bq={bq} "
              f"nm={m.get_tag('NM') if m.has_tag('NM') else '?'} start={m.reference_start}")

t = bam_access.open_tumor()
dump_alt_reads(t)
mate_check(t)
t.close()
n = bam_access.open_normal()
print("normal alt scan:")
for c in n.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                  max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if c.reference_pos == POS0:
        for pr in c.pileups:
            a = pr.alignment
            if pr.query_position is not None and a.query_sequence is not None:
                if a.query_sequence[pr.query_position].upper() == ALT:
                    print("  NORMAL ALT READ", a.query_name)
n.close()
print("done")