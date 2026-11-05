import sys, re, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr15", 75482456, "T", "A"
p0 = POS - 1
W = 20  # +/- window

def md_mismatch_positions(r):
    """Yield list of (ref_pos, alt_base_or_None) of mismatches vs reference from MD tag."""
    if not r.has_tag("MD"):
        return None
    md = r.get_tag("MD")
    out = []
    rp = r.reference_start
    # tokenize MD: numbers, letters, ^bases
    i = 0
    toks = re.findall(r"\d+|[ACGTacgt]+|\^[ACGTacgt]+", md)
    for t in toks:
        if t[0].isdigit():
            rp += int(t)
        elif t[0] == "^":
            rp += len(t) - 1  # deletion consumed ref bases
        else:
            # 't' letters align to sequence letters at same count; mismatch per letter
            q_idx = r.get_reference_positions(full_length=False)
            # simpler: mismatch at each ref pos; read base = seq base aligned to that ref pos
            for k in range(len(t)):
                rp_ref = rp + k
                # find query pos for this ref pos
                qp = None
                a = r.get_aligned_pairs()
                for qp_, rp_ in a:
                    if rp_ == rp_ref:
                        qp = qp_
                        break
                base = r.query_sequence[qp] if qp is not None else "?"
                q = r.query_qualities[qp] if qp is not None else 0
                out.append((rp_ref, base.upper(), q))
            rp += len(t)
    return out

def main():
    for name, fh in (("TUMOR", open_tumor()), ("NORMAL", open_normal())):
        print(f"==== {name} ====")
        alt_rows, ref_mm_sum, ref_reads_n, ref_mm_reads = [], 0, 0, 0
        for r in fh.fetch(CHROM, p0 - 1, p0 + 1):
            if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
                continue
            mms = md_mismatch_positions(r)
            if mms is None:
                continue
            near = [(rp, b, q) for rp, b, q in mms if rp != p0 and abs(rp - p0) <= W]
            # base at locus
            locus = [(rp, b, q) for rp, b, q in mms if rp == p0]
            other = [(rp, b, q) for rp, b, q in mms if rp < p0 - 1 or rp > p0 + 1]
            is_alt = any(b == ALT and abs(rp - p0) == 0 for rp, b, q in mms)
            if is_alt:
                alt_rows.append(dict(start=r.reference_start, nm=r.get_tag("NM") if r.has_tag("NM") else None,
                                     mm_within=near, mm_near_count=len(near), mm_far_count=len(other)))
            else:
                ref_reads_n += 1
                # ref read: locus base matches ref (or is a different mismatch); count reads with MM near
                if len(near) > 0:
                    ref_mm_reads += 1
                ref_mm_sum += len(near)
        print(f"alt reads: {len(alt_rows)}")
        for a in alt_rows:
            print("  start=%d nm=%s mm_near_count=%d mm_far_count=%d near=%s" % (
                a["start"], a["nm"], a["mm_near_count"], a["mm_far_count"],
                json.dumps([x[:2] + [x[2]] for x in a["mm_within"][:6]])))
        print(f"ref reads: {ref_reads_n}, reads with MM within +/-{W}: {ref_mm_reads}, mean MM/read: {ref_mm_sum/max(ref_reads_n,1):.2f}")
        fh.close()

main()