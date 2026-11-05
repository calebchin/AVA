import sys, re
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr9", 104169108, "C", "T"
pos0 = POS - 1

def md_mismatch_offsets(md, start):
    """Reference-relative offsets (vs pos0) of each MD substitution mismatch."""
    out = []
    refpos = start
    for t in re.findall(r"(\d+|\^[A-Za-z]+|[A-Za-z]+)", md):
        if t[0].isdigit():
            refpos += int(t)
        elif t[0] == "^":
            refpos += len(t) - 1
        else:
            for ch in t:  # consecutive mismatched bases each consume 1 ref base
                out.append(refpos - pos0)
                refpos += 1
    return out

def survey(bam, tag):
    rows = []
    for aln in bam.fetch(CHROM, pos0 - 1, pos0 + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        seq, quals = aln.query_sequence, aln.query_qualities
        try: nm = aln.get_tag("NM")
        except KeyError: nm = None
        try: md = aln.get_tag("MD")
        except KeyError: md = None
        qp = None
        if md is not None or seq is not None:
            for p in aln.get_aligned_pairs():
                if p[0] is not None and p[1] == pos0:
                    qp = p[0]; break
        base = bq = None
        if qp is not None and seq:
            base = seq[qp].upper()
            if quals is not None:
                bq = int(quals[qp])
        mm = md_mismatch_offsets(md, aln.reference_start) if md else None
        rows.append(dict(base=base, bq=bq, mq=aln.mapping_quality, nm=nm,
                         rev=aln.is_reverse, start=aln.reference_start, md=md, mm=mm))
    print(f"===== {tag} =====")
    cb = Counter(r["base"] for r in rows)
    print("base counts:", dict(cb))
    refq = sorted(r["bq"] for r in rows if r["base"] == REF)
    print(f"ref n={len(refq)} bq sorted: {refq}")
    print(f"NM dist (all rows): {sorted(Counter(r['nm'] for r in rows).items())}")
    for tag2, pred in (("ALT", lambda r: r["base"] == ALT), ("highNM-REF", lambda r: r["base"] == REF and r["nm"] is not None and r["nm"] >= 4)):
        for r in rows:
            if pred(r):
                offs = [o for o in (r["mm"] or []) if abs(o) <= 15]
                print(f"  {tag2}: bq={r['bq']} mq={r['mq']} nm={r['nm']} rev={r['rev']} start={r['start']} "
                      f"MD={r['md']} | mismatches within +/-15bp of target: {offs}")
    # strand split of reads carrying any nearby mismatch (misalignment cluster check)
    nearby_mm = [r for r in rows if r["mm"] and any(o == 0 or 1 <= abs(o) <= 5 for o in r["mm"])]
    print(f"reads with a mismatch at target or within 5bp: n={len(nearby_mm)} "
          f"(fwd={sum(1 for r in nearby_mm if not r['rev'])}, rev={sum(1 for r in nearby_mm if r['rev'])}) "
          f"their bases: {Counter(r['base'] for r in nearby_mm)}")
    return rows

bt = open_tumor(); survey(bt, "TUMOR"); bt.close()
bn = open_normal(); survey(bn, "NORMAL"); bn.close()
