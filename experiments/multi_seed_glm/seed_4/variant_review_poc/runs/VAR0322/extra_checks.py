"""Extra read-level checks for VAR0322 chr7:150918417 A>T. Read-only; alignment data via bam_access."""
import sys, statistics as st, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr7", 150918417, "A", "T"
pos0 = POS1 - 1

def md_mismatches(aln, pos0):
    """Return list of reference positions with mismatches per MD tag, plus indels."""
    out = {"md_mm": [], "ins": [], "del": []}
    try:
        md = aln.get_tag("MD")
    except KeyError:
        return out
    # parse MD string like "50A10T70"
    refpos = aln.reference_start
    num = ""
    i = 0
    while i < len(md):
        c = md[i]
        if c.isdigit():
            num += c; i += 1; continue
        if c in "ACGTNacgtn":
            refpos += int(num) if num else 0; num = ""
            out["md_mm"].append(refpos)
            refpos += 1; i += 1; continue
        # ^... deletion
        if c == "^":
            j = i + 1; dl = ""
            while j < len(md) and md[j] in "ACGTNacgtn":
                dl += md[j]; j += 1
            refpos += int(num) if num else 0; num = ""
            out["del"].append((refpos, len(dl)))
            refpos += len(dl); i = j; continue
        i += 1
    # insertions from CIGAR
    rp = aln.reference_start
    for op, l in (aln.cigartuples or []):
        if op in (0, 2, 3, 7, 8):
            rp += l
        elif op == 1:
            out["ins"].append(rp)
    return out

def scan(bam, label):
    print(f"=== {label} ===")
    ref_nms, ref_bq = [], []
    alt_rows = []
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None:
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos])
            qlen = aln.query_length or len(aln.query_sequence)
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            rev = aln.is_reverse
            if base == REF:
                ref_nms.append(nm)
                ref_bq.append(bq)
            elif base == ALT:
                mm = md_mismatches(aln, pos0)
                dist_from_5p = qpos if not rev else qlen - 1 - qpos   # cycle from 5' end of original read
                other_mm_near = [p - pos0 for p in mm["md_mm"] if p is not None and abs(p - pos0) <= 15]
                alt_rows.append(dict(
                    rev=rev, bq=bq, nm=nm, qlen=qlen, qpos=qpos,
                    cycle_5p=dist_from_5p,
                    frac_along=round((qpos + 1) / qlen, 3),
                    total_md_mm=len(mm["md_mm"]),
                    md_mm_near=other_mm_near,
                    ins=len(mm["ins"]), dele=len(mm["del"]),
                    ref_start=int(aln.reference_start),
                    cigar=[(op, l) for op, l in (aln.cigartuples or [])],
                ))
    # summarize mate info for alt reads
    vals = [v for v in ref_nms if v is not None]
    print(f"ref reads n={len(ref_nms)} NM mean={round(st.mean(vals),2) if vals else None} "
          f"med={st.median(vals) if vals else None} p90={sorted(vals)[int(0.9*len(vals))-1] if vals else None} "
          f"max={max(vals) if vals else None} nm>=3: {sum(1 for v in vals if v>=3)}")
    print(f"ref BQ mean={round(st.mean(ref_bq),1)} med={st.median(ref_bq)}")
    for r in alt_rows:
        print("ALT:", json.dumps(r))
    return alt_rows

bt = bam_access.open_tumor()
bn = bam_access.open_normal()
scan(bt, "TUMOR")
scan(bn, "NORMAL")