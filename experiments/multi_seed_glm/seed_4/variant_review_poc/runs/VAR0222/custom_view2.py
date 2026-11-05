import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS0, REF, ALT = "chr1", 183067823, "G", "T"

def qidx_for_ref(aln, refp):
    rpos = aln.reference_start
    qi = 0
    for op, ln in aln.cigartuples or []:
        if op in (0, 7, 8):
            if rpos <= refp < rpos + ln:
                return qi + (refp - rpos)
            rpos += ln; qi += ln
        elif op in (2, 3):
            rpos += ln
        elif op in (1, 4):
            qi += ln
    return None

def scan(bam, label):
    alt = []
    ref_nm = []
    for c in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                        max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if c.reference_pos != POS0:
            continue
        for pr in c.pileups:
            a = pr.alignment
            qpos = pr.query_position
            if qpos is None or a.query_sequence is None:
                continue
            base = a.query_sequence[qpos].upper()
            if a.has_tag("NM"):
                nm = int(a.get_tag("NM"))
                if base == REF and not (a.is_secondary or a.is_supplementary or a.is_duplicate):
                    ref_nm.append(nm)
            if base == ALT:
                mate = -1 if not a.is_paired else (1 if a.is_read1 else 2)
                print(f"[{label}] ALT read {a.query_name} mate=R{mate} rev={a.is_reverse} "
                      f"mapq={a.mapping_quality} bq={int(a.query_qualities[qpos]) if a.query_qualities else '?'} "
                      f"nm={int(a.get_tag('NM')) if a.has_tag('NM') else '?'} dup={a.is_duplicate} "
                      f"cigar={a.cigarstring}")
                try:
                    m = bam.mate(a)
                except ValueError:
                    print(f"    mate: none")
                    continue
                qidx = qidx_for_ref(m, POS0)
                mbase = mbq = None
                if qidx is not None and m.query_sequence is not None:
                    mbase = m.query_sequence[qidx].upper()
                    mbq = int(m.query_qualities[qidx]) if m.query_qualities is not None else None
                print(f"    mate: mate={1 if m.is_read1 else 2 if m.is_paired else '?'} rev={m.is_reverse} "
                      f"mapq={m.mapping_quality} base={mbase} bq={mbq} "
                      f"nm={int(m.get_tag('NM')) if m.has_tag('NM') else '?'} "
                      f"cigar={m.cigarstring} start={m.reference_start} nmate_r2alt={None}")
    ref_nm.sort()
    n = len(ref_nm)
    ge = lambda t: sum(1 for x in ref_nm if x >= t)
    print(f"[{label}] ref NM background: n={n} min={ref_nm[:5]} p50={ref_nm[n//2] if n else None} "
          f"max={ref_nm[-5:] if n else None} ge1={ge(1)} ge2={ge(2)} ge3={ge(3)} ge4={ge(4)}")

t = bam_access.open_tumor(); scan(t, "TUMOR"); t.close()
n = bam_access.open_normal(); scan(n, "NORMAL"); n.close()
print("done")